// Written for solidcorex. Apache-2.0.
//! A surface continued as itself only as far as given geodesics run ([`extend_to_hold`]).
//!
//! The pin continues a NURBS surface three times the distance past every side, a length met by
//! a search on the net, before it shoots an edge's geodesics on it (`trim_extend::curved`,
//! `GROWTH`). That length is not the geodesics' need: a net can stop short of it on a surface
//! that holds them all (a ball's quarter, asked 9 for geodesics of 3), and the search costs more
//! than the geodesics. Here the geodesics are shot first, on the surface as far as it goes, and
//! each side one leaves by is moved on by its own rate there times the length it has left, until
//! none leaves. The surface past a side is its end pieces' own polynomials ([`super::extend`]),
//! so the box changes no point of it and no length is solved for.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::closure::{Tol, closes};
use scx_nurbs_surface::{Boundary, ParamAxis};

use super::sides::{form_of, side_on};
use crate::geodesic_offset::{WAY_SLACK, Way, geodesic_way, settled_way};
use crate::procedural::Definition;
use crate::{GeodesicOffsetError, Surface, SurfaceError};

/// A geodesic a surface is continued to hold: from `from` along `along`, `length` long.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ray {
    /// A point on the surface.
    pub from: Point3,
    /// Its direction, taken into the tangent plane there.
    pub along: Vec3,
    /// How long it is.
    pub length: Length,
}

/// A surface continued to hold its geodesics ([`extend_to_hold`]).
#[derive(Clone, Debug)]
pub struct Held {
    /// The surface, on the source's parameters.
    pub surface: Surface,
    /// The box it is continued over.
    pub to: Extent2d,
    /// What it rests on that is measured: the closure of each direction.
    pub owed: Vec<Owed>,
}

/// The room left past a geodesic's end and beside its start, as a share of its length: the geodesics between two of
/// those given end within the square of their spacing of them, and one along a side keeps to it
/// by rounding only.
const ROOM: f64 = 1.0 / 16.0;

/// The most times the sides are moved on: each move at least about doubles the way on a net
/// whose parameter speeds up, or halves the share of it that is asked where the net refuses.
const MOVES: usize = 256;

/// The most one move takes a side on, in widths of the box: where a net's parameter runs out the
/// rates grow as its square, and moves by them alone would leave in a few steps every box a net
/// can be read over, before the geodesics are seen to gain nothing.
const WIDTHS: f64 = 4.0;

/// Why a surface does not hold its geodesics ([`extend_to_hold`]).
#[derive(Clone, Debug, PartialEq)]
pub enum HoldError {
    /// The net has no more surface as itself that way: a further move of the sides took no
    /// geodesic on, and the one at `ray` of those given had then run to `reach`, the shortest
    /// share of its length of any. `reach` is measured, not proved. The limit
    /// is the net's parametrisation's, not the shape's: another net of the same surface may go
    /// on (a conic's parameter reaches its infinity where its weights put it).
    Ends {
        /// Which of the geodesics given.
        ray: usize,
        /// How far along it the net goes.
        reach: Length,
    },
    /// The search ended before its answer was known: the sides moved the most times they may, or
    /// the next box is past the numbers there are. Nothing is said of how far the net goes.
    Unsettled,
    /// A geodesic that is not run, or an extension not made for another reason.
    Geodesic(GeodesicOffsetError),
}

impl From<GeodesicOffsetError> for HoldError {
    fn from(err: GeodesicOffsetError) -> Self {
        Self::Geodesic(err)
    }
}

impl From<SurfaceError> for HoldError {
    fn from(err: SurfaceError) -> Self {
        Self::Geodesic(err.into())
    }
}

/// `surface` continued as itself past the sides of its box `from` (at least the source's box
/// `face`, over which its sides are read) by which `rays` leave it, until each runs all its
/// length in the box, with [`ROOM`] to spare where the net has it. A side the source closes
/// across, or that is one point, is left: a geodesic leaving there still leaves.
///
/// # Errors
///
/// [`HoldError::Ends`] where a move of the sides no longer takes a geodesic on by the
/// tolerance: the net's parameter runs out, or its weights stop being positive, before the
/// geodesic does; [`HoldError::Unsettled`] where the moves end before that is seen. Else a
/// geodesic's own errors and those of [`super::extend`].
pub fn extend_to_hold(
    surface: &Surface,
    face: Extent2d,
    from: Extent2d,
    rays: &[Ray],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Held, HoldError> {
    hold_in(surface, face, from, rays, tolerance, MOVES, budget, stop)
}

/// [`extend_to_hold`] in at most `moves` moves of the sides.
#[allow(clippy::too_many_arguments)] // extend_to_hold's inputs, and the moves
fn hold_in(
    surface: &Surface,
    face: Extent2d,
    from: Extent2d,
    rays: &[Ray],
    tolerance: Length,
    moves: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Held, HoldError> {
    let left = sides_left(surface, face)?;
    let mut to = from;
    let mut on = extend_as_itself(surface, to, budget, stop)?;
    let mut before: Vec<f64> = vec![f64::NEG_INFINITY; rays.len()];
    // the geodesics settled from now on: they ended nearer a side than their own error when the
    // search was about to answer by them
    let mut close: Vec<bool> = vec![false; rays.len()];
    // the share of a move asked: halved each time the net refuses one
    let mut share = 1.0;
    let mut roomed = false;
    for _ in 0..moves {
        // u low, u high, v low, v high: what the geodesics lack, and the room past their ends
        let (mut lacks, mut room) = ([0.0_f64; 4], [0.0_f64; 4]);
        // of the geodesics that leave: the one with the least share of its length run, and
        // whether the last move took any of them on
        let mut least: Option<(f64, usize, f64)> = None;
        let mut gains = false;
        let mut unsure: Vec<usize> = Vec::new();
        for (i, ((ray, was), close)) in rays.iter().zip(&mut before).zip(&close).enumerate() {
            let length = ray.length.mm();
            let mut shoot = |shot: Shot| {
                shot(
                    &on, &to, ray.from, ray.along, ray.length, tolerance, budget, stop,
                )
            };
            let way = shoot(if *close { settled_way } else { geodesic_way })?;
            if !*close && margin(to, &way, length, left) <= WAY_SLACK * tolerance.mm() {
                unsure.push(i);
            }
            let ask = wanted(&on, to, &way, length);
            let mut held = true;
            for (side, (gone, spare)) in ask.into_iter().enumerate() {
                if left.get(side) == Some(&true) {
                    continue;
                }
                if let (Some(l), Some(r)) = (lacks.get_mut(side), room.get_mut(side)) {
                    *l = l.max(gone);
                    *r = r.max(spare);
                }
                held &= gone == 0.0;
            }
            if !held {
                gains |= way.ran - *was > tolerance.mm();
                // of two that run out together, to the tolerance, the first given
                let part = way.ran / length;
                if least.is_none_or(|(l, _, _)| part < l - tolerance.mm() / length) {
                    least = Some((part, i, way.ran));
                }
            }
            *was = way.ran;
        }
        let lacking = lacks.iter().any(|&l| l > 0.0);
        let runs_out = !gains && least.is_some();
        let holds = !lacking && (roomed || room.iter().all(|&r| r == 0.0));
        if (runs_out || holds) && !unsure.is_empty() {
            for i in unsure {
                if let (Some(c), Some(was)) = (close.get_mut(i), before.get_mut(i)) {
                    // read another way from here on: what it gains is counted anew
                    (*c, *was) = (true, f64::NEG_INFINITY);
                }
            }
            continue;
        }
        // Named only once none is taken on: one still gaining may yet pass the others.
        if !gains && let Some((_, ray, ran)) = least {
            return Err(HoldError::Ends {
                ray,
                reach: Length::from_mm(ran),
            });
        }
        if holds {
            return Ok(Held {
                surface: on,
                to,
                owed: vec![Owed::SurfaceClosure],
            });
        }
        // The room is asked with every move, and once by itself: near where a net's parameter
        // runs out there is always more to ask.
        roomed = !lacking;
        let [u0, u1, v0, v1] = [0, 1, 2, 3].map(|side: usize| {
            let at = |by: &[f64; 4]| by.get(side).copied().unwrap_or(0.0);
            let width = if side < 2 {
                to.x_interval()
            } else {
                to.y_interval()
            }
            .length();
            share * (at(&lacks) + at(&room)).min(WIDTHS * width)
        });
        let next = Extent2d::from_bounds(
            to.x_min() - u0,
            to.y_min() - v0,
            to.x_max() + u1,
            to.y_max() + v1,
        );
        let Some(next) = next else {
            if lacking {
                return Err(HoldError::Unsettled);
            }
            // every geodesic runs whole in this box: only room was asked
            return Ok(Held {
                surface: on,
                to,
                owed: vec![Owed::SurfaceClosure],
            });
        };
        match extend_as_itself(surface, next, budget, stop) {
            Ok(x) => (on, to) = (x, next),
            Err(SurfaceError::Nurbs(err)) if err.kind() == ErrorKind::Refused => {
                // The weights stop being positive before `next`: half as far from here on. A
                // search for where the net ends, not another way to continue it; the geodesics
                // are not shot on a net that did not move, so none reads as taken nowhere.
                share *= 0.5;
                before.fill(f64::NEG_INFINITY);
                if share < f64::EPSILON {
                    return Err(SurfaceError::Nurbs(err).into());
                }
            }
            Err(err) => return Err(err.into()),
        }
    }
    // The last move is not looked at: what was read before it says nothing of the box it made.
    Err(HoldError::Unsettled)
}

/// `surface` over the box `to`, continued as itself: [`super::extend`], and an offset as the
/// offset of its base so continued, its net fitted again over the box.
///
/// # Errors
///
/// Those of [`super::extend`] and, for an offset, of its fit.
// perf: a fit for each move of an offset's sides.
pub fn extend_as_itself(
    surface: &Surface,
    to: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Surface, SurfaceError> {
    if let Surface::Procedural(p) = surface
        && let Definition::Offset(o) = p.definition()
    {
        let base_to = super::flipped(to, o.flip());
        let base = extend_as_itself(o.base(), base_to, budget, stop)?;
        return Ok(super::offset_over(o, base, base_to, budget, stop)?.0);
    }
    Ok(super::extend_paid(surface, to, budget, stop)?.surface)
}

/// [`geodesic_way`] or [`settled_way`].
type Shot = fn(
    &Surface,
    &Extent2d,
    Point3,
    Vec3,
    Length,
    Length,
    &mut Budget,
    &Stop,
) -> Result<Way, GeodesicOffsetError>;

/// How much of its length `way`, of a geodesic `length` long, has left at the side of `to` it
/// leaves by; or, ending in the box, how much farther it would go to a side at its rate there. A
/// side in `left` is not counted. Within the way's own error of nothing, whether it leaves is not
/// known: it is settled then, as the offset that follows settles its own.
fn margin(to: Extent2d, way: &Way, length: f64, left: [bool; 4]) -> f64 {
    if way.leaves {
        return length - way.ran;
    }
    let [low_u, high_u, low_v, high_v] = left;
    let past = |x: f64, low: f64, high: f64, rate: f64, (no_low, no_high): (bool, bool)| {
        if rate < 0.0 && !no_low {
            (x - low) / -rate
        } else if rate > 0.0 && !no_high {
            (high - x) / rate
        } else {
            f64::INFINITY
        }
    };
    let (at, (a, b)) = (way.end, way.rate);
    past(at.x, to.x_min(), to.x_max(), a, (low_u, high_u)).min(past(
        at.y,
        to.y_min(),
        to.y_max(),
        b,
        (low_v, high_v),
    ))
}

/// How far past each side of `to` (u low, u high, v low, v high) `way`, of a geodesic `length`
/// long on `on`, asks the box to go: for the length it has left, at its rate there, and for the
/// room past its end and beside its start. One that starts along a side and bends in is held on
/// the side for its first step where rounding points it out, an error of the step's square that
/// its halvings do not settle: with room beside the start it is not on a side.
fn wanted(on: &Surface, to: Extent2d, way: &Way, length: f64) -> [(f64, f64); 4] {
    let gone = if way.leaves { length - way.ran } else { 0.0 };
    let start = asked(on, to, (way.start, (0.0, 0.0)), 0.0, length);
    let mut both = asked(on, to, (way.end, way.rate), gone, length);
    for (x, y) in both.iter_mut().zip(start) {
        x.1 = x.1.max(y.1);
    }
    both
}

/// [`wanted`] at one point of a geodesic, with its parameters' rates there and the length `gone`
/// it still has to go.
fn asked(
    on: &Surface,
    to: Extent2d,
    (at, rate): (Point2, (f64, f64)),
    gone: f64,
    length: f64,
) -> [(f64, f64); 4] {
    let jet = on.jet::<1>(at, [scx_nurbs::Approach::Below; 2]);
    let speed = |i: usize, j: usize| jet.get(i, j).map_or(0.0, Vec3::length);
    let sides = |x: f64, low: f64, high: f64, rate: f64, speed: f64| {
        // the room in the parameter; near a pole, where it runs round in no length, a share of
        // the box
        let room = ROOM * (length / speed).min(high - low);
        // half the room is enough where there is some, so a side moved once is not moved again
        let past = |short: f64, rate: f64| {
            let lacks = (rate.max(0.0) * gone - short).max(0.0);
            let spare = if short < 0.5 * room { room } else { 0.0 };
            (lacks, spare)
        };
        [past(x - low, -rate), past(high - x, rate)]
    };
    let [u0, u1] = sides(at.x, to.x_min(), to.x_max(), rate.0, speed(1, 0));
    let [v0, v1] = sides(at.y, to.y_min(), to.y_max(), rate.1, speed(0, 1));
    [u0, u1, v0, v1]
}

/// The sides of `surface`'s box `face` (u low, u high, v low, v high) that are not continued,
/// as [`super::extend_sides_over`] leaves them: across a direction it closes in, and one point.
fn sides_left(surface: &Surface, face: Extent2d) -> Result<[bool; 4], SurfaceError> {
    let Some((form, flip)) = form_of(surface, face)? else {
        return Ok([false; 4]);
    };
    let u = closes(&form, ParamAxis::U, Tol::Scaled);
    let v = closes(&form, ParamAxis::V, Tol::Scaled);
    let point = |side| {
        form.boundary_collapsed(side_on(side, flip), 0.0)
            .unwrap_or(false)
    };
    Ok([
        u || point(Boundary::UMin),
        u || point(Boundary::UMax),
        v || point(Boundary::VMin),
        v || point(Boundary::VMax),
    ])
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// Row `PF6493`: a flat patch 10 wide has room for a geodesic of 1000 past its side, but one
    /// move takes a side at most four widths on. Stopped after one or two moves the geodesic is
    /// still gaining: no reach is named, for the last one read is not the net's.
    #[test]
    fn a_search_cut_short_names_no_reach() {
        let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 0.0],
            [0.0, 8.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 8.0, 0.0],
        ];
        let s: Surface = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None)
            .unwrap()
            .into();
        let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let ray = Ray {
            from: Point3::new(10.0, 4.0, 0.0),
            along: Vec3::new(1.0, 0.0, 0.0),
            length: Length::from_mm(1000.0),
        };
        let hold = |moves: usize| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let tol = Length::from_mm(1e-6);
            hold_in(&s, bx, bx, &[ray], tol, moves, &mut budget, &stop)
        };
        for moves in [1, 2] {
            assert_eq!(hold(moves).unwrap_err(), HoldError::Unsettled, "{moves}");
        }
        assert!(hold(MOVES).unwrap().to.x_max() >= 101.0);
    }
}
