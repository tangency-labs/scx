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
//!   and keeps the shape as far as a coarse net can. The faces must be wound alike.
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
//! stay too, and so does one whose direction or normal is not defined: its two neighbours lie on
//! each other, or its faces have no area or cancel, as where a cage is folded flat.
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

use std::collections::{BTreeMap, BTreeSet};

use scx_num::vector3d::{Point3, Vec3};

use super::{COORDINATE_LIMIT, bad, unit};
use crate::error::{CageError, Result};
use crate::model::{Cage, Incidence};

/// The most steps one call takes.
pub const MAX_STEPS: usize = 1_000;

/// A sum of vector areas at most this part of what its faces could add up to has cancelled: far
/// from the origin the rounding of the coordinates alone leaves more than nothing.
const CANCELLED: f64 = 1e-6;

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
/// The edit turns with the cage, so it keeps a symmetry of the cage, to rounding, when `chosen`
/// has it too.
///
/// # Errors
/// Those of [`Cage::incidence`]; a `strength` outside 0..=1, more than [`MAX_STEPS`] steps, a
/// chosen control the cage does not have, and a control outside the coordinate budget, before or
/// after. For [`Relax::EvenOut`] also a face of fewer than three corners, and two faces that run
/// along their common edge the same way.
pub fn relax(
    cage: &Cage,
    chosen: &[usize],
    how: Relax,
    strength: f64,
    steps: usize,
) -> Result<Vec<Point3>> {
    relax_watched(cage, chosen, how, strength, steps, |_| Ok(()))
}

/// [`relax`], calling `ask` with the size of the work before it is done, and ending with its
/// error: once for reading the cage, with its controls, face corners and tags and the length of
/// `chosen`, then before each step, with the neighbours and face corners the step reads.
///
/// # Errors
/// Those of [`relax`], and `ask`'s.
pub fn relax_watched<E: From<CageError>>(
    cage: &Cage,
    chosen: &[usize],
    how: Relax,
    strength: f64,
    steps: usize,
    mut ask: impl FnMut(usize) -> core::result::Result<(), E>,
) -> core::result::Result<Vec<Point3>, E> {
    if !(0.0..=1.0).contains(&strength) || steps > MAX_STEPS {
        return Err(bad("smoothing has a strength of 0..1 and at most 1000 steps").into());
    }
    let corners: usize = cage.faces.iter().map(Vec::len).sum();
    let tags = cage.creases.len() + cage.corners.len() + cage.seams.len() + cage.pins.len();
    ask(cage.points.len() + corners + tags + chosen.len())?;
    within_budget(&cage.points)?;
    let incidence = cage.incidence()?;
    let ways = ways(cage, &incidence, chosen)?;
    let areas = match how {
        Relax::Smooth => BTreeSet::new(),
        Relax::EvenOut => {
            wound_alike(&cage.faces)?;
            let free = ways.iter().filter(|(_, way)| matches!(way, Way::Free(_)));
            free.filter_map(|(control, _)| incidence.around.get(*control))
                .flatten()
                .copied()
                .collect()
        }
    };
    let work = ways.iter().map(|(_, way)| way.reads()).sum::<usize>()
        + areas
            .iter()
            .filter_map(|&face| cage.faces.get(face))
            .map(Vec::len)
            .sum::<usize>();
    let mut points = cage.points.clone();
    for _ in 0..steps {
        ask(work)?;
        let mut normals = BTreeMap::new();
        for &face in &areas {
            let corners = cage.faces.get(face).map_or(&[][..], Vec::as_slice);
            normals.insert(face, Area::of(&points, corners)?);
        }
        let moves = ways
            .iter()
            .map(|(control, way)| {
                let faces = incidence.around.get(*control).into_iter().flatten();
                let normal = || Area::normal(faces.filter_map(|face| normals.get(face)));
                Ok((*control, way.step(&points, *control, how, normal)?))
            })
            .collect::<Result<Vec<_>>>()?;
        for (control, step) in moves {
            if let Some(point) = points.get_mut(control) {
                *point += step * (0.5 * strength);
            }
        }
    }
    within_budget(&points)?;
    Ok(points)
}

fn within_budget(points: &[Point3]) -> Result<()> {
    let inside = |p: &Point3| p.is_finite() && p.to_vec().length() <= COORDINATE_LIMIT;
    if points.iter().all(inside) {
        Ok(())
    } else {
        Err(bad("a control is outside the Form coordinate budget"))
    }
}

/// Whether the faces have areas and agree on which side is out: no two run along an edge the
/// same way.
fn wound_alike(faces: &[Vec<usize>]) -> Result<()> {
    let mut walked = BTreeSet::new();
    for face in faces {
        if face.len() < 3 {
            return Err(bad("evening out needs faces of at least three corners"));
        }
        for (&a, &b) in face.iter().zip(face.iter().cycle().skip(1)) {
            if !walked.insert([a, b]) {
                return Err(bad("evening out needs faces that are wound alike"));
            }
        }
    }
    Ok(())
}

/// A face's vector area.
struct Area {
    /// Twice the vector area, taken about the face's first corner so that it keeps its digits far
    /// from the origin.
    twice: Vec3,
    /// What the lengths alone would allow it to be.
    most: f64,
}

impl Area {
    fn of(points: &[Point3], face: &[usize]) -> Result<Self> {
        let mut area = Self {
            twice: Vec3::ZERO,
            most: 0.0,
        };
        let Some((&first, rest)) = face.split_first() else {
            return Ok(area);
        };
        let origin = at(points, first)?;
        let mut last = Vec3::ZERO;
        for &corner in rest {
            let next = at(points, corner)? - origin;
            area.twice += last.cross(next);
            area.most += last.length() * next.length();
            last = next;
        }
        Ok(area)
    }

    /// The unit normal of these faces together, if they have one.
    fn normal<'a>(areas: impl Iterator<Item = &'a Self>) -> Option<Vec3> {
        let (mut twice, mut most) = (Vec3::ZERO, 0.0);
        for area in areas {
            twice += area.twice;
            most += area.most;
        }
        let length = twice.length();
        (length > CANCELLED * most).then(|| twice / length)
    }
}

fn at(points: &[Point3], control: usize) -> Result<Point3> {
    let point = points.get(control).copied();
    point.ok_or_else(|| bad("smoothing names a control the cage does not have"))
}

impl Way {
    /// How many controls a step reads.
    fn reads(&self) -> usize {
        match self {
            Self::Free(neighbours) => 1 + neighbours.len(),
            Self::Slide(_) => 3,
        }
    }

    /// The whole way of `control`; a step of strength 1 goes half of it.
    fn step(
        &self,
        points: &[Point3],
        control: usize,
        how: Relax,
        normal: impl FnOnce() -> Option<Vec3>,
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
                    Relax::EvenOut => {
                        Ok(normal().map_or(Vec3::ZERO, |normal| step - along(step, Some(normal))))
                    }
                }
            }
        }
    }
}

/// How each of `chosen` moves, once each; those that stay are left out.
fn ways(cage: &Cage, incidence: &Incidence, chosen: &[usize]) -> Result<Vec<(usize, Way)>> {
    let corners = cage.corner_sharpness();
    let held: BTreeSet<usize> = cage.pins.iter().copied().collect();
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
