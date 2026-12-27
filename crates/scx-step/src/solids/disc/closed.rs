// Written for solidcorex. Apache-2.0.
//! Whether a disc swept round a closed path keeps clear of itself.
//!
//! `scx-make` asks that of an open path, and unites the parts that meet. A closed one it builds as it
//! is, with walls through each other where it comes back near itself; so it is asked here, by the
//! same rule ([`Stretches::clear_where_it_comes_back`]).
//!
//! The rule reads a path from its start to its end, and those of a closed one are the same place. So
//! three parts are read, each two thirds of the way round and a third on from the last: any two
//! places are both on one of them, and none is all of the way.

use std::f64::consts::TAU;

use scx_make::{Piece, Refusal, Rotation, Sections, Stretches};
use scx_num::fmath;
use scx_num::vector3d::Vec3;

/// The corners of the regular polygon round the disc that stands for it.
const CORNERS: u8 = 16;

/// Whether no two sections of a disc of `radius` meet on its way along `pieces`, lines and arcs that
/// go on without a corner and end where they start: [`Refusal::MeetsItself`], at fractions of the way,
/// where that is not proved. `spend` is asked before the pieces and so many pairs of parts of them are
/// gone through.
///
/// # Errors
///
/// What `spend` gives.
pub(super) fn keeps_clear<E>(
    pieces: &[Piece],
    radius: f64,
    zone: f64,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<(), Refusal>, E> {
    let round: f64 = pieces.iter().map(Piece::length).sum();
    let sections = Sections {
        reach: radius,
        width: radius,
        off: 0.0,
        lean: 1.0,
        spread: None,
    };
    for third in 0..3_u8 {
        spend(pieces.len())?;
        let from = f64::from(third) / 3.0;
        let (stretches, corners) = part(pieces, radius, round, [from, from + 2.0 / 3.0]);
        let clear = stretches.clear_where_it_comes_back_on(&sections, zone, &corners, spend)?;
        if let Err(why) = clear {
            return Ok(Err(match why {
                Refusal::MeetsItself { first, second } => {
                    let [first, second] = [first, second].map(|f| f % 1.0);
                    Refusal::MeetsItself { first, second }
                }
                why => why,
            }));
        }
    }
    Ok(Ok(()))
}

/// The part of `pieces`, `round` long, between two fractions of the way, the second past 1 where it
/// goes on past the start; and the corners round the disc at its start, from the centre.
fn part(pieces: &[Piece], radius: f64, round: f64, span: [f64; 2]) -> (Stretches, Vec<Vec3>) {
    let [from, to] = span.map(|f| f * round);
    let mut out = Stretches::new();
    // The way the disc faces at the start of the part, and how it is turned since.
    let mut first: Option<Vec3> = None;
    let mut turned = Rotation::IDENTITY;
    let mut hi = 0.0;
    for (at, piece) in pieces.iter().chain(pieces).enumerate() {
        let (lo, long) = (hi, piece.length());
        hi += long;
        let (a, b) = (from.max(lo), to.min(hi));
        if a >= b {
            continue;
        }
        let of = [a, b].map(|s| (s - lo) / long);
        let at = (at, [a, b].map(|s| s / round));
        match *piece {
            Piece::Line { from, to } => {
                let way = to - from;
                let Some(along) = way.normalized() else {
                    continue;
                };
                let line = (from + way * of[0], from + way * of[1]);
                let normal = turned.apply(*first.get_or_insert(along.as_vec()));
                out.line_framed(line, normal, 0.0, at.1, (at.0, Some(turned)));
            }
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                let start = centre + Rotation::about(axis, angle * of[0]).apply(start - centre);
                let angle = angle * (of[1] - of[0]);
                let along = axis.as_vec().cross(start - centre).normalized();
                let Some(along) = along else {
                    continue;
                };
                let normal = turned.apply(*first.get_or_insert(along.as_vec()));
                let arc = (centre, axis, start, angle);
                out.arc_framed(arc, normal, 0.0, at.1, (at.0, Some(turned)));
                turned = Rotation::about(axis, angle).after(&turned);
            }
            // None is read of a file.
            Piece::Helix { .. } => {}
        }
    }
    (out, first.map_or_else(Vec::new, |way| corners(way, radius)))
}

/// The corners of the regular polygon round the disc of `radius` that faces along `way`, from its
/// centre.
fn corners(way: Vec3, radius: f64) -> Vec<Vec3> {
    let x = way.any_perp().as_vec();
    let y = way.cross(x);
    let step = TAU / f64::from(CORNERS);
    let far = radius / fmath::cos(step / 2.0);
    let corner = |k: u8| {
        let (s, c) = fmath::sin_cos(step * f64::from(k));
        x * (far * c) + y * (far * s)
    };
    (0..CORNERS).map(corner).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    use scx_num::vector3d::{Point3, UnitVec3};

    /// Out and back in ten turns that lie side by side, and round to the start.
    fn comb() -> Vec<Piece> {
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let mut pieces = Vec::new();
        let arc = |centre: Point3, start: Point3, axis: UnitVec3, angle: f64| Piece::Arc {
            centre,
            axis,
            start,
            angle,
        };
        for k in 0..10_u32 {
            let x = 20.0 * f64::from(k);
            let (from, to) = (at(x, 0.0), at(x, 30.0));
            pieces.push(Piece::Line { from, to });
            pieces.push(arc(at(x + 5.0, 30.0), to, -UnitVec3::Z, PI));
            let (from, to) = (at(x + 10.0, 30.0), at(x + 10.0, 0.0));
            if k < 9 {
                pieces.push(Piece::Line { from, to });
                pieces.push(arc(at(x + 15.0, 0.0), to, UnitVec3::Z, PI));
            } else {
                let to = at(x + 10.0, -20.0);
                pieces.push(Piece::Line { from, to });
                pieces.push(arc(at(x + 5.0, -20.0), to, -UnitVec3::Z, PI / 2.0));
                let (from, to) = (at(x + 5.0, -25.0), at(5.0, -25.0));
                pieces.push(Piece::Line { from, to });
                pieces.push(arc(at(5.0, -20.0), to, -UnitVec3::Z, PI / 2.0));
                let (from, to) = (at(0.0, -20.0), at(0.0, 0.0));
                pieces.push(Piece::Line { from, to });
            }
        }
        pieces
    }

    /// The caller is asked again and again on the way, and where it ends that no more is gone through
    /// and nothing is said of the path.
    #[test]
    fn a_walk_that_is_ended() {
        let pieces = comb();
        let walk = |most: usize| {
            let (mut asked, mut spent) = (0, 0);
            let clear = keeps_clear(&pieces, 2.0, 1e-5, &mut |n| {
                asked += 1;
                if asked > most {
                    return Err("stopped");
                }
                spent += n;
                Ok(())
            });
            (clear, asked, spent)
        };
        let (clear, asked, spent) = walk(usize::MAX);
        assert_eq!(clear, Ok(Ok(())));
        // Three parts, each asked for its pieces twice, and for pairs more than once.
        assert!(asked > 12 && spent > 6 * pieces.len(), "{asked} {spent}");
        for most in [0, 1, asked / 2, asked - 1] {
            let (clear, again, _) = walk(most);
            assert_eq!((clear, again), (Err("stopped"), most + 1));
        }
    }
}
