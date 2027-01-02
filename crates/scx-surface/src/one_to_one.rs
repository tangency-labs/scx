// Written for solidcorex. Apache-2.0.
//! Whether a surface runs through itself, proved on its enclosures: one to one over a box of its
//! parameters ([`injective`]), and two boxes' images clear of each other ([`apart`]). A `false` is
//! no proof either way: a surface that crosses itself never gives `true`, and one that does not
//! gives it once the pieces are small enough, which each caller bounds.

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use crate::Surface;

/// The vector of no length.
const NIL: Vec3 = Vec3::new(0.0, 0.0, 0.0);

/// A search cut short: no answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Halted {
    /// The caller's work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the call.
    Stopped,
}

/// The partials of `s` over every point of `r`, enclosed, by its kind: a procedural surface's
/// from its definition, any other's from its formula or net. `None` where they are not.
fn partials_over(s: &Surface, r: Extent2d) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
    let jet = match s {
        Surface::Procedural(p) => p.defining_jet_over(r),
        _ => s.jet_over(r),
    }?;
    Some((jet.su, jet.sv))
}

/// Whether `s` is proved one to one over `about`, a convex box: with `a`, `b` its partials at
/// the middle, `m0`, `m1` their dual pair and `D` the partials of `(m0 . S, m1 . S)` in the
/// parameters scaled by `|a|`, `|b|`, the symmetric part of `D` is positive definite over
/// every piece of the box. Then for two of its points `x`, `y` the integral of
/// `(y - x) . D (y - x)` along the segment between them, which stays in the box, is positive,
/// so their images under that linear map of `S` differ, and so do their places. `most`: the pieces
/// it is cut into at most; more needed is no proof, `false`.
///
/// # Errors
///
/// [`Halted::Exhausted`] and [`Halted::Stopped`]: a unit is charged per piece.
pub fn injective(
    s: &Surface,
    about: Extent2d,
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    injective_over(s, vec![about], about.mid(), most, budget, stop)
}

/// [`injective`] over `parts` that are one convex box of parameters once those past a closed
/// surface's cut are put a turn on: the box runs across the cut, where the surface joins itself
/// (its two end rows one row), so it is continuous there and the integral crosses it. The pair is
/// read at `at`.
///
/// # Errors
///
/// As [`injective`].
pub fn injective_over(
    s: &Surface,
    parts: Vec<Extent2d>,
    at: Point2,
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    let Some(pair) = partials_at(s, at) else {
        return Ok(false);
    };
    injective_by(s, parts, pair, most, budget, stop)
}

/// [`injective_over`] the one or two rectangles two cells touch in, the pair read midway between the
/// partials at their middles ([`midway`]), so that a corner at the cut is read from both its sides.
///
/// # Errors
///
/// As [`injective`], and a unit is charged for each middle before any is read.
pub(crate) fn injective_across(
    s: &Surface,
    parts: &[Extent2d],
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    if parts.len() > most {
        return Ok(false);
    }
    paid(parts.len(), budget, stop)?;
    let mut read = Vec::with_capacity(parts.len());
    for r in parts {
        let Some(pair) = partials_at(s, r.mid()) else {
            return Ok(false);
        };
        read.push(pair);
    }
    let [Some(a), Some(b)] = [0, 1].map(|i| midway(read.iter().filter_map(|p| p.get(i).copied())))
    else {
        return Ok(false);
    };
    injective_by(s, parts.to_vec(), [a, b], most, budget, stop)
}

/// The two partials of `s` at `at`.
fn partials_at(s: &Surface, at: Point2) -> Option<[Vec3; 2]> {
    let jet = s.jet::<1>(at, [Approach::Above; 2]);
    Some([jet.get(1, 0)?, jet.get(0, 1)?])
}

/// [`injective_over`] with the pair `a`, `b` given.
fn injective_by(
    s: &Surface,
    parts: Vec<Extent2d>,
    [a, b]: [Vec3; 2],
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let det = aa * bb - ab * ab;
    if det.is_nan() || det <= 0.0 {
        return Ok(false);
    }
    // any fixed numbers serve: a poor pair only fails the test
    let (la, lb) = (aa.sqrt(), bb.sqrt());
    let m0 = (a * bb - b * ab) * (la / det);
    let m1 = (b * aa - a * ab) * (lb / det);
    let along = |m: Vec3, d: Vec3<Ivl>, l: f64| {
        (d.x * Ivl::from(m.x) + d.y * Ivl::from(m.y) + d.z * Ivl::from(m.z)) / Ivl::from(l)
    };
    settled(s, parts, most, budget, stop, |r| {
        let Some((su, sv)) = partials_over(s, r) else {
            return false;
        };
        let (p, q) = (along(m0, su, la), along(m1, sv, lb));
        let off = (along(m0, sv, lb) + along(m1, su, la)) * Ivl::from(0.5);
        p.is_positive()
            && q.is_positive()
            && (Ivl::from(p.lo) * Ivl::from(q.lo) - off.square()).is_positive()
    })
}

/// The direction midway between those of `partials`, as long as they are on average: the one that
/// leans least from any of two, whichever is the longer. One partial alone is itself. `None` where
/// one has no direction or two are opposite.
fn midway(partials: impl Iterator<Item = Vec3>) -> Option<Vec3> {
    let all: Vec<Vec3> = partials.collect();
    if let [one] = all.as_slice() {
        return Some(*one);
    }
    let (mut way, mut length, mut n) = (NIL, 0.0, 0.0);
    for p in all {
        way += p.normalized()?.as_vec();
        length += p.length();
        n += 1.0;
    }
    Some(way.normalized()?.as_vec() * (length / n))
}

/// Whether the images of `these` and `those` are proved clear of each other: each pair cut,
/// the larger in space first, until its boxes are apart. `most` boxes are placed at most,
/// and as many pairs; more asked at once is not begun.
///
/// # Errors
///
/// As [`injective`]: a unit is charged per box.
pub fn apart(
    s: &Surface,
    these: &[Extent2d],
    those: &[Extent2d],
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    let mut placed = these.len().saturating_add(those.len());
    let pairs = these.len().saturating_mul(those.len());
    if placed > most || pairs > most {
        return Ok(false);
    }
    let mut place = |rs: &[Extent2d]| -> Result<Option<Vec<(Extent2d, Extent3d)>>, Halted> {
        let mut out = Vec::with_capacity(rs.len());
        for &r in rs {
            read(budget, stop)?;
            let Some(b) = s.box_over(r) else {
                return Ok(None);
            };
            out.push((r, b));
        }
        Ok(Some(out))
    };
    let (Some(a), Some(b)) = (place(these)?, place(those)?) else {
        return Ok(false);
    };
    let clear = |x: &(Extent2d, Extent3d), y: &(Extent2d, Extent3d)| x.1.intersect(y.1).is_none();
    let mut left = Vec::new();
    for x in &a {
        left.extend(b.iter().filter(|y| !clear(x, y)).map(|&y| (*x, y)));
    }
    while let Some((x, y)) = left.pop() {
        let (cut, whole) = if x.1.size().length() >= y.1.size().length() {
            (x, y)
        } else {
            (y, x)
        };
        let halves = halved(s, cut.0);
        placed += halves.len();
        if halves.len() != 2 || placed > most {
            return Ok(false);
        }
        let Some(halves) = place(&halves)? else {
            return Ok(false);
        };
        left.extend(
            halves
                .into_iter()
                .filter(|h| !clear(h, &whole))
                .map(|h| (h, whole)),
        );
    }
    Ok(true)
}

/// Whether `holds` is so of every piece of `boxes`, each cut in [`halved`] until it is. The pieces
/// read and those left to read are `most` together at most.
///
/// # Errors
///
/// As [`injective`]: a unit is charged per piece.
pub fn settled(
    s: &Surface,
    mut boxes: Vec<Extent2d>,
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
    holds: impl Fn(Extent2d) -> bool,
) -> Result<bool, Halted> {
    let mut asked = boxes.len();
    if asked > most {
        return Ok(false);
    }
    while let Some(r) = boxes.pop() {
        read(budget, stop)?;
        if holds(r) {
            continue;
        }
        let parts = halved(s, r);
        asked += parts.len();
        if parts.len() != 2 || asked > most || !(r.x_length() > 0.0 || r.y_length() > 0.0) {
            return Ok(false);
        }
        boxes.extend(parts);
    }
    Ok(true)
}

/// Pays for `units` of work before it is done, the stop asked first.
pub(crate) fn paid(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halted> {
    stop.check().map_err(|_| Halted::Stopped)?;
    budget.charge(units as u64).map_err(Halted::Exhausted)
}

/// One box read: charged, and the stop polled.
fn read(budget: &mut Budget, stop: &Stop) -> Result<(), Halted> {
    budget.charge(1).map_err(Halted::Exhausted)?;
    if stop.is_set() {
        return Err(Halted::Stopped);
    }
    Ok(())
}

/// `r` cut across the middle of its side the longer in space, as the partials at its middle
/// read it.
#[must_use]
pub fn halved(s: &Surface, r: Extent2d) -> Vec<Extent2d> {
    let m = r.mid();
    let jet = s.jet::<1>(m, [Approach::Above; 2]);
    let speed = |d: Option<Vec3>| d.map_or(0.0, Vec3::length);
    let along_u = speed(jet.get(1, 0)) * r.x_length() >= speed(jet.get(0, 1)) * r.y_length();
    let two = if along_u {
        [
            [r.x_min(), r.y_min(), m.x, r.y_max()],
            [m.x, r.y_min(), r.x_max(), r.y_max()],
        ]
    } else {
        [
            [r.x_min(), r.y_min(), r.x_max(), m.y],
            [r.x_min(), m.y, r.x_max(), r.y_max()],
        ]
    };
    two.into_iter()
        .filter_map(|[a, b, c, d]| Extent2d::from_bounds(a, b, c, d))
        .collect()
}

/// Boxes covering `a` outside `b`: none where `b` holds it.
#[must_use]
pub fn less(a: Extent2d, b: Extent2d) -> Vec<Extent2d> {
    let Some(i) = a.intersect(b) else {
        return vec![a];
    };
    let (x, y) = (a.x_interval(), a.y_interval());
    let mut out = Vec::new();
    let mut push = |x: Option<Extent1d>, y: Option<Extent1d>| {
        if let (Some(x), Some(y)) = (x, y) {
            out.push(Extent2d::from_intervals(x, y));
        }
    };
    let strip = |lo: f64, hi: f64| (lo < hi).then(|| Extent1d::new(lo, hi)).flatten();
    push(strip(x.min(), i.x_min()), Some(y));
    push(strip(i.x_max(), x.max()), Some(y));
    push(Some(i.x_interval()), strip(y.min(), i.y_min()));
    push(Some(i.x_interval()), strip(i.y_max(), y.max()));
    out
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::{Budget, Extent2d, Halted, Stop, Surface, injective_across};

    /// A surface that is one point has no direction at either middle, so that reading them answers
    /// `false` at once: any other answer was given before they were read.
    #[test]
    fn the_middles_are_paid_for_before_they_are_read() {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, vec![[1.0, 2.0, 3.0]; 4]).unwrap();
        let point = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let s = Surface::Nurbs(Arc::new(point));
        let parts = [[0.75, 1.0], [0.0, 0.25]]
            .map(|[lo, hi]| Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap());
        let (going, stopped) = (Stop::new(), Stop::new());
        stopped.set();
        let ask = |most, limit, stop| {
            let mut budget = Budget::new(limit);
            let found = injective_across(&s, &parts, most, &mut budget, stop);
            (found, budget.used())
        };
        assert_eq!(ask(8, 2, &going), (Ok(false), 2), "read");
        for short in [0, 1] {
            let (found, _) = ask(8, short, &going);
            assert!(matches!(found, Err(Halted::Exhausted(_))), "{short}");
        }
        assert_eq!(ask(8, 2, &stopped), (Err(Halted::Stopped), 0));
        for most in [0, 1] {
            assert_eq!(ask(most, 2, &going), (Ok(false), 0), "{most}");
        }
    }
}
