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
/// go on without a corner and end where they start.
///
/// # Errors
///
/// [`Refusal::MeetsItself`], at fractions of the way, where that is not proved.
pub(super) fn keeps_clear(pieces: &[Piece], radius: f64, zone: f64) -> Result<(), Refusal> {
    let round: f64 = pieces.iter().map(Piece::length).sum();
    let sections = Sections {
        reach: radius,
        width: radius,
        off: 0.0,
        lean: 1.0,
        spread: None,
    };
    for third in 0..3_u8 {
        let from = f64::from(third) / 3.0;
        let (stretches, corners) = part(pieces, radius, round, [from, from + 2.0 / 3.0]);
        stretches
            .clear_where_it_comes_back(&sections, zone, &corners)
            .map_err(|why| match why {
                Refusal::MeetsItself { first, second } => {
                    let [first, second] = [first, second].map(|f| f % 1.0);
                    Refusal::MeetsItself { first, second }
                }
                why => why,
            })?;
    }
    Ok(())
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
