// Written for solidcorex. Apache-2.0.
//! Whether two strands of a bridge meet anywhere in space.
//!
//! On openings that are tilted two strands can meet at different parts of their ways, and in
//! different rows. So every straight piece of each strand is held against every piece of each
//! other one that comes near it. Two meet where they come as near as rounding leaves two lines
//! that cross: a millionth of the strands' distance on the opening where they are closer.
//!
//! Pieces that come near each other are looked for within a reach taken from the size of the
//! openings, wherever the bridge lies. Each two are held against each other as they are found and
//! none are kept, for strands that lie close together have very many.
//!
//! Two strands may end in one point of an opening. Their pieces there may meet in it, but not
//! run on along each other. A strand given twice may run along itself.

use core::ops::ControlFlow;

use scx_algo::box_tree::BoxTree;
use scx_num::extent3d::Extent3d;
use scx_num::line::nearest_on_segment;
use scx_num::vector3d::Point3;

use super::{CROSSED, ROUNDING, through::Corner};
use crate::error::CageError;

/// A straight piece of the strand `strand`.
struct Piece {
    strand: usize,
    ends: [Corner; 2],
}

/// Whether any two of `strands` meet, each given by its corners from the first opening over the
/// rings to the second. Names from `rings` on are those of points on rings. `ask` hears of the
/// work before it is done, and its error ends the search.
pub(super) fn meet_anywhere<E: From<CageError>>(
    strands: &[Vec<Corner>],
    rings: usize,
    mut ask: impl FnMut(usize) -> Result<(), E>,
) -> Result<bool, E> {
    let search = Search::of(strands, &mut ask)?;
    let meeting = |a: &Piece, b: &Piece| {
        let pair = strands.get(a.strand).zip(strands.get(b.strand));
        pair.and_then(|(one, other)| allowed(one, other))
            .is_some_and(|near| a.meets(b, rings, near))
    };
    search.any_near(ask, meeting)
}

/// The straight pieces of all strands, and how near two have to be to be looked at.
struct Search {
    pieces: Vec<Piece>,
    boxes: Vec<Extent3d>,
    /// The strand of each piece.
    strands: Vec<usize>,
    /// No two strands that are farther apart than this meet: at least [`allowed`] of any two.
    reach: f64,
}

impl Search {
    fn of<E>(
        strands: &[Vec<Corner>],
        ask: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut search = Self {
            pieces: Vec::new(),
            boxes: Vec::new(),
            strands: Vec::new(),
            reach: 0.0,
        };
        let mut openings: [Option<Extent3d>; 2] = [None; 2];
        let mut farthest = 0.0_f64;
        for (strand, corners) in strands.iter().enumerate() {
            ask(corners.len())?;
            for (&from, &to) in corners.iter().zip(corners.iter().skip(1)) {
                // (every corner is finite, so every piece has a box)
                if let Some(bounds) = Extent3d::hull([from.1, to.1]) {
                    search.boxes.push(bounds);
                    search.strands.push(strand);
                    search.pieces.push(Piece {
                        strand,
                        ends: [from, to],
                    });
                }
            }
            for (opening, end) in openings.iter_mut().zip([corners.first(), corners.last()]) {
                let end = end.and_then(|corner| Extent3d::from_point(corner.1));
                *opening = match (*opening, end) {
                    (Some(before), Some(end)) => Some(before.union(end)),
                    (before, end) => before.or(end),
                };
            }
            for corner in corners {
                farthest = farthest.max(corner.1.to_vec().length());
            }
        }
        // Two strands are no farther apart on an opening than the corners of its box. Only the
        // part for rounding knows how far away the origin is. Twice both, for the rounding here.
        let across = openings.iter().flatten().map(|o| o.min().distance(o.max()));
        let widest = across.fold(0.0, f64::max);
        search.reach = 2.0 * (CROSSED * widest + ROUNDING * farthest);
        Ok(search)
    }

    /// Whether `meeting` holds for any two pieces of different strands within reach of each other.
    fn any_near<E>(
        &self,
        mut ask: impl FnMut(usize) -> Result<(), E>,
        mut meeting: impl FnMut(&Piece, &Piece) -> bool,
    ) -> Result<bool, E> {
        ask(self.boxes.len())?;
        let tree = BoxTree::new(&self.boxes);
        let ended = tree.visit_self_pairs_across(&self.strands, self.reach, |pair| {
            if let Err(why) = ask(1) {
                return ControlFlow::Break(Err(why));
            }
            let pair = pair.and_then(|(a, b)| self.pieces.get(a).zip(self.pieces.get(b)));
            if pair.is_some_and(|(a, b)| meeting(a, b)) {
                return ControlFlow::Break(Ok(true));
            }
            ControlFlow::Continue(())
        });
        match ended {
            ControlFlow::Break(answer) => answer,
            ControlFlow::Continue(()) => Ok(false),
        }
    }
}

/// How near two strands may come to each other, or `None` where both their ends are the same.
fn allowed(one: &[Corner], other: &[Corner]) -> Option<f64> {
    let ends = [(one.first()?, other.first()?), (one.last()?, other.last()?)];
    let apart = ends
        .iter()
        .filter(|(a, b)| !same_end(a, b))
        .map(|(a, b)| a.1.distance(b.1))
        .min_by(f64::total_cmp)?;
    let farthest = ends
        .iter()
        .flat_map(|(a, b)| [a.1, b.1])
        .map(|p| p.to_vec().length())
        .fold(0.0, f64::max);
    Some(CROSSED * apart + ROUNDING * farthest)
}

/// Whether two ends are one point of the cage, or two that lie on each other.
fn same_end(a: &Corner, b: &Corner) -> bool {
    a.0 == b.0 || a.1 == b.1
}

impl Piece {
    fn meets(&self, other: &Self, rings: usize, near: f64) -> bool {
        let ([a, b], [c, d]) = (self.ends, other.ends);
        // A point of an opening that both strands have: the ends across from it must keep off the
        // other piece. No two strands have a point of a ring in common.
        for (at, to, from, past) in [(a, b, c, d), (a, b, d, c), (b, a, c, d), (b, a, d, c)] {
            if at.0 < rings && from.0 < rings && same_end(&at, &from) {
                return off(to.1, [from.1, past.1]) <= near || off(past.1, [at.1, to.1]) <= near;
            }
        }
        between([a.1, b.1], [c.1, d.1]) <= near
    }
}

/// How far `p` is from the segment.
fn off(p: Point3, [a, b]: [Point3; 2]) -> f64 {
    nearest_on_segment(p, a, b).0.distance(p)
}

/// How far two segments are from each other. They are nearest at an end of one, or where the
/// line square to both meets them inside.
fn between([a, b]: [Point3; 2], [c, d]: [Point3; 2]) -> f64 {
    let ends = [
        off(a, [c, d]),
        off(b, [c, d]),
        off(c, [a, b]),
        off(d, [a, b]),
    ];
    let nearest = ends.into_iter().fold(f64::INFINITY, f64::min);
    let (u, v, way) = (b - a, d - c, c - a);
    let square = u.cross(v);
    let size = square.dot(square);
    let (s, t) = (way.cross(v).dot(square), way.cross(u).dot(square));
    let inside = size > 0.0 && (0.0..=size).contains(&s) && (0.0..=size).contains(&t);
    if inside {
        nearest.min(way.dot(square).abs() / size.sqrt())
    } else {
        nearest
    }
}

#[cfg(test)]
mod tests;
