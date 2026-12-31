// Written for solidcorex. Apache-2.0.
//! Smooth and even out: two edits that move chosen controls toward the middle of their
//! neighbours.
//!
//! One step moves a control `p` by `strength · (m − p)/2`, where `m` is the average of the
//! controls that share an edge with it. All controls move at once, from where the step before
//! left them.
//!
//! - [`Relax::Smooth`] takes the whole move, which calms a rough net. Repeated, it also shrinks
//!   a closed cage.
//! - [`Relax::EvenOut`] takes the part of the move along the surface: the part across it, along
//!   the area-weighted normal of the faces at `p`, is left out. It spaces the controls evenly
//!   and keeps the shape as far as a coarse net can.
//!
//! A sharp edge is a boundary edge or a crease of any sharpness. Both edits treat a control by
//! how many it has:
//!
//! | sharp edges at `p` | what it does |
//! |---|---|
//! | none, or one (a crease that ends here) | moves as above |
//! | two | slides: `m` is the middle of its two neighbours `a`, `b` along the rim or crease, and only the part of the move along `b − a` is taken |
//! | three or more | stays |
//!
//! A tagged corner, a pinned control, the corner of a sheet (one face) and a control no face has
//! stay too, and so does one whose direction or normal is not defined.
//!
//! Seams are not looked at: a control on a seam moves like any other.
//!
//! **Why a full step goes half the way.** Where the average turns a pattern of the net into `μ`
//! times itself, a step turns it into `1 − strength (1 − μ)/2` times itself. `μ` is between −1
//! and 1, so that is never below 0: no pattern grows or changes its sign. The pattern with
//! `μ = −1` moves neighbours against each other, as on a chessboard, and one full step takes it
//! out. The whole way would only change its sign, and it would turn a cage of four corners, where
//! `μ = −1/3`, inside out.
//!
//! A net round a deep notch can still fold, as with any move toward the middle. A smaller
//! `strength` helps less there than leaving those controls out.

use std::collections::BTreeSet;

use scx_num::vector3d::{Point3, Vec3};

use super::{COORDINATE_LIMIT, bad, control_normals, unit};
use crate::error::Result;
use crate::model::Cage;

/// The most steps one call takes.
pub const MAX_STEPS: usize = 1_000;

/// Which part of the move toward the neighbours' average a control takes.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Relax {
    /// All of it.
    Smooth,
    /// The part along the surface.
    EvenOut,
}

/// How one chosen control moves.
enum Way {
    /// Toward the average of these.
    Free(Vec<usize>),
    /// Along the line through these two, toward their middle.
    Slide([usize; 2]),
}

/// The cage's controls after `steps` steps of `how` on the controls `chosen` (see the module
/// text). The others keep their places. `strength` is from 0 to 1, where 1 goes half the way.
///
/// The edit turns with the cage, so it keeps a symmetry of the cage when `chosen` has it too.
///
/// # Errors
/// Those of [`Cage::incidence`]; a `strength` outside 0..=1, more than [`MAX_STEPS`] steps, a
/// chosen control or pin the cage does not have, and a control outside the coordinate budget.
pub fn relax(
    cage: &Cage,
    chosen: &[usize],
    how: Relax,
    strength: f64,
    steps: usize,
) -> Result<Vec<Point3>> {
    if !(0.0..=1.0).contains(&strength) || steps > MAX_STEPS {
        return Err(bad(
            "smoothing has a strength of 0..1 and at most 1000 steps",
        ));
    }
    if cage
        .points
        .iter()
        .any(|p| !p.is_finite() || p.to_vec().length() > COORDINATE_LIMIT)
    {
        return Err(bad("a control is outside the Form coordinate budget"));
    }
    let ways = ways(cage, chosen)?;
    let mut points = cage.points.clone();
    for _ in 0..steps {
        let normals = match how {
            Relax::Smooth => Vec::new(),
            Relax::EvenOut => control_normals(&points, &cage.faces)?,
        };
        let moves = ways
            .iter()
            .map(|(control, way)| {
                let normal = normals.get(*control).copied();
                Ok((*control, way.step(&points, *control, how, normal)?))
            })
            .collect::<Result<Vec<_>>>()?;
        for (control, step) in moves {
            if let Some(point) = points.get_mut(control) {
                *point += step * (0.5 * strength);
            }
        }
    }
    Ok(points)
}

fn at(points: &[Point3], control: usize) -> Result<Point3> {
    let point = points.get(control).copied();
    point.ok_or_else(|| bad("smoothing names a control the cage does not have"))
}

impl Way {
    /// The whole way of `control`; a step of strength 1 goes half of it.
    fn step(
        &self,
        points: &[Point3],
        control: usize,
        how: Relax,
        normal: Option<Vec3>,
    ) -> Result<Vec3> {
        let here = at(points, control)?;
        let along = |step: Vec3, way: Option<Vec3>| way.map_or(Vec3::ZERO, |d| d * step.dot(d));
        match self {
            Self::Slide([a, b]) => {
                let (a, b) = (at(points, *a)?, at(points, *b)?);
                Ok(along(a.midpoint(b) - here, unit(b - a)))
            }
            Self::Free(neighbours) => {
                let mut step = Vec3::ZERO;
                for &neighbour in neighbours {
                    step += (at(points, neighbour)? - here) / neighbours.len() as f64;
                }
                match how {
                    Relax::Smooth => Ok(step),
                    Relax::EvenOut => Ok(normal
                        .and_then(unit)
                        .map_or(Vec3::ZERO, |normal| step - along(step, Some(normal)))),
                }
            }
        }
    }
}

/// How each of `chosen` moves, once each; those that stay are left out.
fn ways(cage: &Cage, chosen: &[usize]) -> Result<Vec<(usize, Way)>> {
    let incidence = cage.incidence()?;
    let corners = cage.corner_sharpness();
    let mut held: BTreeSet<usize> = BTreeSet::new();
    for &pin in &cage.pins {
        at(&cage.points, pin)?;
        held.insert(pin);
    }
    let mut ways = Vec::new();
    for control in chosen.iter().copied().collect::<BTreeSet<_>>() {
        at(&cage.points, control)?;
        let faces = incidence.around.get(control).map_or(0, Vec::len);
        let tagged = corners
            .get(control)
            .is_some_and(|&sharpness| sharpness > 0.0);
        if faces < 2 || tagged || held.contains(&control) {
            continue;
        }
        let (mut all, mut sharp) = (Vec::new(), Vec::new());
        for edge in incidence.incident.get(control).into_iter().flatten() {
            let Some(edge) = incidence.edges.get(*edge) else {
                continue;
            };
            let [a, b] = edge.vertices;
            let other = if a == control { b } else { a };
            all.push(other);
            if edge.sharpness > 0.0 || edge.faces.contains(&None) {
                sharp.push(other);
            }
        }
        match *sharp.as_slice() {
            [] | [_] => ways.push((control, Way::Free(all))),
            [a, b] => ways.push((control, Way::Slide([a, b]))),
            _ => {}
        }
    }
    Ok(ways)
}

#[cfg(test)]
mod tests;
