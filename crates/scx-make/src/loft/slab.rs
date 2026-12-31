// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09:
// `solidcore-kernel/src/primitive/primitive_creation/p3/construct.rs` (`SectionPlanes` and its
// use in `create_skin_from_faces_traced`).
// Upstream record (verbatim from there): Not upstream: section faces that are planes, three or
// more, all parallel to the first (within `EFF_ZERO_DEG`) and strictly in order along its normal.
// Changes: where the heights reach farther and the chord-length skin is proved to come back
// through an end section, the loft is refused (the pin keeps that skin and its check refuses the
// body after). A section that is a point (a loft's apex) is a row at its own height. A sheet through
// closed plane sections takes the same rule as the solid (the pin makes a plane face of each
// closed plane section, capped or not).

//! The parameters a skin takes across its sections ([`skinned`]).
//!
//! The skin is made at the sections' chord lengths. Between parallel planes that skin can leave
//! the slab between the first and the last: a section that steps far sideways for a small rise
//! gets a long step in `v`, and the height's interpolant overshoots. At the planes' heights every
//! wall's height is linear in `v` and the skin stays in the slab, but its other coordinates can
//! swing far out (a waist near its first section turns through its own axis). So the heights are
//! tried only where the chord-length skin leaves the slab, and kept only where they reach less far
//! out of the slab and of the sections' box. Both are read on control points: a skin of positive
//! weights lies in their convex hull.
//!
//! **Chord ends (#29644).** Where the heights reach farther and the loft's ends are free, an end
//! behind whose plane some interior control row of the chord-length net lies leaves toward its
//! neighbouring section instead: each control point's derivative across the end section is the
//! straight step to the same control point of the next section over their parameters' step
//! ([`skin_chord_ends`](super::build::skin_chord_ends)), the pin's `skinned_surface_with_chord_ends`.
//! A net behind neither plane keeps the chord-length skin, bit for bit.
//!
//! Where the skin kept still leaves an end section, turns and comes back through that section's
//! inside, it crosses the solid's end face there ([`Slab::crosses`]); it is not a loft of the
//! sections then, and the loft is refused ([`LoftRefusal::BackThroughEnd`]). Before #29644 the
//! pin kept such a skin (`loft-crosses-its-own-end`, fixed in pin 22ba5d37ce for free ends); its
//! check refuses the body after, where it finds the crossing (#24030).
//!
//! **Back down through itself (PF6872).** Every row across is level, so where the height turns
//! the wall goes back through the heights it came by, and may cross itself there. A loft to a
//! point whose skin is proved to ([`sinks`]) has no last section to leave by a chord. It is at
//! the heights instead, however far out they reach: there no two rows are at one height. Placed
//! so it may still thin to nothing on the way, to a segment or a point, and is then refused
//! ([`LoftRefusal::Pinched`]), as is one whose slices turn over ([`LoftRefusal::TurnsOver`]). Where
//! neither that nor that its slices are clear of themselves
//! ([`apart`]) is proved, the loft is built and owes [`Owed::HeightSlices`]. A skin that is not
//! proved to cross itself stays at the chord lengths, as the pin's always does
//! (`bug:loft-walls-cross-between-sections`).
//!
//! **Proved closer (#27281).** The control points overstate a skin's reach: a plane-distance
//! skin whose net swings out can still lie closer to the sections than a chord-length skin that
//! does leave the slab. Where the nets do not show the heights reaching less far, the walls are
//! read on certified hulls instead ([`Slab::certified_closer`]): each Bézier patch cut into
//! eighths across the sections, the heights' skin proved within the zone of the slab
//! everywhere, its reach out of the slab and the sections' box bounded above, and a point of the
//! chord-length skin (a patch corner, which is on the surface) proved farther out of the slab
//! than that bound; the heights' skin must also be proved regular, as it can stay in the box and
//! pinch to a point. Circles widening sharply over the first step (SolidCraft#27243) are kept
//! between their end planes so.
//!
//! **Made again.** A closed wall between free ends that is then seen to run past a section or through
//! itself is made another way, or the loft refused ([`super::stack`]). Where the sections have weights
//! the pin spaces them otherwise, by points on the curves ([`on_the_curves`]), and it leaves a free end
//! by a cubic always; so its wall may be sound where this one is not. The wall is then left as it was,
//! and the caller warned of what was seen ([`Doubt`]).
//!
//! **Chord lengths.** The parameters are the mean over the columns of control points. A closed
//! section's first point is also its last, so one point counts twice: the last piece's start, the
//! corner before the first one given, as in the pin. A loft that asks for
//! [`LoftRules::curve_spacing`] takes them between points on the curves instead.
//!
//! Read `docs/17-loft-decisions.md` before you change how a loft is spaced.

use core::convert::Infallible;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{FitError, Param, parameters};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::{SurfaceFitError, grid_parameters};
use scx_nurbs_surface::hull::Hull;
use scx_nurbs_surface::skin::Skinned;
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_surface::Surface;

use super::build::MAX_DEGREE;
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::leave::sound;
use super::rules::LoftRules;
use super::scale::{Scale, scale};
use super::slices::{Fault, apart, faulty, sinks};
use super::stack::{A_POINT, Doubt, Meter, Reading, Stack, fault, remade};

/// The angle (radians) below which two sections' planes are parallel: the pin's `EFF_ZERO_DEG`,
/// `1e-4` degrees.
const PARALLEL_PLANES: f64 = 1e-4 * core::f64::consts::PI / 180.0;

/// How often an interval or a curve is halved before the search is given up.
pub(super) const HALVINGS: usize = 40;

/// How far apart, against their size, two weights still count as one: the rounding of bringing a curve
/// of equal weights to the others' degree and knots.
const ALIKE: f64 = 1e-12;

/// The fewest sections the heights are tried for: two have the parameters 0 and 1 either way.
const FEWEST: usize = 3;

/// A section's plane: a point of it and its normal. A section that is a point has no normal.
pub(super) type SectionPlane = (Point3, Option<Vec3>);

/// A skin, the parameters its sections are at, and what the choice of them owes.
pub(super) type At = (Vec<f64>, Skinned<3>, Option<Owed>);

/// The skin `skin` makes through `wires`, at their chord lengths or at the heights of their
/// planes (the [module](self)'s rule). `planes` are the sections' planes, `None` when one is not
/// in a plane.
pub(super) fn skinned(
    wires: &CompatibleCurves<3>,
    planes: Option<&[SectionPlane]>,
    closed: bool,
    rules: LoftRules,
    zone: f64,
    mut skin: impl FnMut(&[f64]) -> Result<Skinned<3>, LoftError>,
    free: Option<FreeEnds<'_>>,
    stop: &Stop,
) -> Result<(At, Option<Doubt>), LoftError> {
    // (a point is no section to lean at)
    let sections = planes.is_some_and(|p| p.iter().all(|(_, normal)| normal.is_some()));
    let slab = planes.and_then(Slab::of);
    rules.check()?;
    let (mut leave, mut look, cubic) = match free {
        Some(f) => (Some((f.leave, f.degree)), f.look, f.cubic),
        None => (None, None, false),
    };
    // What the two rules of a free loft are about.
    let stacked = stacked(closed, planes);
    let on_curves = rules.curve_spacing && stacked && curved(wires);
    let v = match look.as_deref_mut().filter(|_| on_curves) {
        Some(budget) => {
            let meter = &mut Meter::new(budget, stop);
            let v = on_the_curves(wires, closed, meter, stop)?;
            meter.settle()?;
            v
        }
        None => chord_lengths(wires, closed, rules, stop)?,
    };
    // (a wall that is made again is cubic: only for a caller that asked for no less)
    let again = look.filter(|_| cubic);
    let on_curves = on_curves && again.is_some();
    // The pin's wall is another one where sections have weights, by its spacing, and where free ends
    // leave by less than a cubic, as a capped loft's through three sections do.
    let spaced = !on_curves && wires.weights().is_some() && !rules.weighted_spacing;
    let ends = (rules.cubic_ends && stacked && again.is_some()).then_some(MAX_DEGREE);
    let lower = ends.is_none() && (leave.as_ref()).is_some_and(|(_, degree)| *degree < MAX_DEGREE);
    let mut choose = |v, degree: Option<usize>| {
        let leave = (leave.as_mut()).map(|(leave, own)| (&mut **leave, degree.unwrap_or(*own)));
        chosen(
            wires,
            planes,
            slab.as_ref(),
            v,
            zone,
            &mut skin,
            leave,
            stop,
        )
    };
    let chosen = choose(v, ends)?;
    let mut doubt = None;
    if let (Some(slab), Some(budget)) = (&slab, again.filter(|_| closed && sections)) {
        let meter = &mut Meter::new(budget, stop);
        let (stations, made, _) = &chosen.at;
        let stack = slab.stack();
        doubt = match fault(&made.surface, stations, &stack, zone, meter)? {
            Reading::Clear | Reading::Unread => None,
            // (one grid's word is not enough to change the wall)
            Reading::Unconfirmed(seen) => Some(seen),
            Reading::Wrong(seen) => {
                // The pin looks at its own wall, and where that one is not seen wrong keeps it. This
                // one is left as it is there: that another wall is clear, or was not read, says
                // nothing for this one.
                let kept = (spaced || lower) && {
                    meter.step(A_POINT * wires.points().len())?;
                    let v = if spaced || on_curves {
                        on_the_curves(wires, closed, meter, stop)?
                    } else {
                        chord_lengths(wires, closed, rules, stop)?
                    };
                    match choose(v, Some(MAX_DEGREE)) {
                        Ok(other) => {
                            let (stations, made, _) = &other.at;
                            let other = fault(&made.surface, stations, &stack, zone, meter)?;
                            !matches!(other, Reading::Wrong(_))
                        }
                        Err(e @ (LoftError::Stopped(_) | LoftError::Exhausted(_))) => {
                            return Err(e);
                        }
                        Err(_) => false,
                    }
                };
                if !kept && let Some((again, owed)) = remade(wires, seen, &stack, meter)? {
                    return Ok(((slab.heights.clone(), again, owed), None));
                }
                Some(seen)
            }
        };
        meter.settle()?;
    }
    if chosen.back {
        return Err(LoftError::Refused(LoftRefusal::BackThroughEnd));
    }
    Ok((chosen.at, doubt))
}

/// The skin [`skinned`] takes before it asks whether the wall runs through itself.
struct Chosen {
    at: At,
    /// Whether it is proved to come back through an end section.
    back: bool,
}

impl From<At> for Chosen {
    fn from(at: At) -> Self {
        Self { at, back: false }
    }
}

/// The skin at the chord lengths, at the heights, or with chord ends ([module](self)).
#[allow(clippy::too_many_arguments)] // (what `skinned` is given, and its slab)
fn chosen(
    wires: &CompatibleCurves<3>,
    planes: Option<&[SectionPlane]>,
    slab: Option<&Slab>,
    v: Vec<f64>,
    zone: f64,
    skin: &mut impl FnMut(&[f64]) -> Result<Skinned<3>, LoftError>,
    leave: Option<(&mut ChordEnds<'_>, usize)>,
    stop: &Stop,
) -> Result<Chosen, LoftError> {
    let chords = skin(&v)?;
    // Whether the first section and the last are points.
    let tips = planes.map_or([false; 2], |p| {
        [p.first(), p.last()].map(|e| matches!(e, Some((_, None))))
    });
    let to_point = tips != [false; 2];
    let Some(slab) = slab else {
        return Ok((v, chords, None).into());
    };
    if !slab.left_by(&chords.surface, zone) {
        return Ok((v, chords, None).into());
    }
    // Heights that make no skin (a rise too small to solve with) leave the first one.
    let Ok(level) = skin(&slab.heights) else {
        return Ok((v, chords, None).into());
    };
    let sections = corners(wires.points());
    let reach = |s: &Skinned<3>| slab.reach(&s.surface, sections);
    if reach(&level) < reach(&chords)
        || slab.certified_closer(&chords.surface, &level.surface, sections, zone, stop)?
    {
        return Ok((slab.heights.clone(), level, None).into());
    }
    // Free ends whose chord-length net goes behind an end plane leave toward their neighbours
    // instead (the pin's #29644): the ends behind whose planes some interior control row lies.
    // A point is no section to leave by a chord.
    if let Some((leave, degree)) = leave.filter(|_| !to_point) {
        let behind = slab.behind(&chords.surface);
        if behind != [false, false] {
            let left = leave(&v, behind, degree)?;
            let back = slab.crosses(wires, &left.surface, &v, zone);
            let at = (v, left, None);
            return Ok(Chosen { at, back });
        }
    }
    // Back down through itself on the way to a point: at the heights, however far out they reach.
    // The two proofs read a skin toward its point, so one that starts at it is read back.
    // perf: up to two copies of the skin, only for one that starts at a point and leaves the slab.
    let toward = |s: &NurbsSurface<3>| {
        let back = matches!(tips, [true, false]);
        back.then(|| s.reversed(ParamAxis::V))
    };
    let turned = to_point.then(|| toward(&chords.surface)).flatten();
    let down = turned.as_ref().unwrap_or(&chords.surface);
    if to_point && sinks(down, (slab.origin, slab.n), zone) {
        let turned = toward(&level.surface);
        let owed = if apart(turned.as_ref().unwrap_or(&level.surface), slab.n) {
            None
        } else if let Some(Scale::Points { .. }) = scale(&level.surface, &slab.heights, tips, zone)
        {
            // Copies of one section, each at a height of its own, and one or more of them a point:
            // the lobes between are embedded, and `super::crossing` puts a vertex there (PF7206).
            None
        } else if let Some(fault) = faulty(&level.surface, Some(slab.n), zone) {
            // A neck of one point is refused where it is not proved to be one alone.
            return Err(LoftError::Refused(match fault {
                Fault::Pinched(pinch) => LoftRefusal::Pinched { at: pinch.at },
                Fault::TurnsOver(at) => LoftRefusal::TurnsOver { at },
            }));
        } else {
            Some(Owed::HeightSlices)
        };
        return Ok((slab.heights.clone(), level, owed).into());
    }
    let back = slab.crosses(wires, &chords.surface, &v, zone);
    let at = (v, chords, None);
    Ok(Chosen { at, back })
}

/// The chord lengths of the [module](self) through `wires`: between their control points, or by
/// [`LoftRules::weighted_spacing`] between their homogeneous ones, `(w x, w y, w z, w)`, `stop` then
/// polled at every one of a wire's points: a loft along rails asks for these again in every round.
pub(super) fn chord_lengths(
    wires: &CompatibleCurves<3>,
    closed: bool,
    rules: LoftRules,
    stop: &Stop,
) -> Result<Vec<f64>, LoftError> {
    rules.check()?;
    let columns = wires.knot_vector().point_count();
    if rules.weighted_spacing {
        return match wires.weighted_points().zip(wires.weights()) {
            Some((points, weights)) => {
                let homogeneous = points.iter().zip(weights).map(|(p, &w)| {
                    let [x, y, z] = *p;
                    [x, y, z, w]
                });
                mean_spacing(&twice(wires, homogeneous.collect(), closed), columns, stop)
            }
            None => mean_spacing(
                &twice(wires, wires.points().to_vec(), closed),
                columns,
                stop,
            ),
        };
    }
    let points = twice(wires, wires.points().to_vec(), closed);
    let net = Net::new(wires.count(), columns, points)?;
    Ok(grid_parameters(&net, Param::ChordLength)
        .map_err(|e| LoftError::Defect(LoftDefect::Fit(e)))?
        .0)
}

/// Whether the sections are closed ones in order on three or more parallel planes, none of them a point:
/// what [`LoftRules::curve_spacing`] and [`LoftRules::cubic_ends`] are for.
fn stacked(closed: bool, planes: Option<&[SectionPlane]>) -> bool {
    let whole = |p: &&[SectionPlane]| p.iter().all(|(_, normal)| normal.is_some());
    closed && planes.filter(whole).and_then(Slab::of).is_some()
}

/// The sections `wires` as a loft of free ends takes them by [`LoftRules::curve_spacing`]: the weights
/// of each brought to a mean of 1 at the joints of its pieces. `None` where they are to stay as given,
/// or have that mean already, as those of drawn lines and arcs do.
///
/// A factor common to all the weights of a section draws the same curve, but the skin is fitted to the
/// weights as they are: sections of the same circles with factors of 1, 0.62 and 1 had no skin, and with
/// 1, 2 and 3 another one (solidcore's still do). The points stay as they are, bit for bit.
pub(super) fn even(
    wires: &CompatibleCurves<3>,
    planes: Option<&[SectionPlane]>,
    closed: bool,
    rules: LoftRules,
) -> Result<Option<CompatibleCurves<3>>, LoftError> {
    let Some(weights) = wires.weights().filter(|_| rules.curve_spacing) else {
        return Ok(None);
    };
    if !stacked(closed, planes) {
        return Ok(None);
    }
    let knots = wires.knot_vector();
    let (start, _) = knots.ends();
    let governed = knots.knots().get(1..).unwrap_or_default();
    // (a piece is a knot of 1 long, and the curve goes through a control point at each joint)
    let joint = |near: &[f64]| match near {
        [first, .., last] => first == last && (first - start).fract() == 0.0,
        [only] => (only - start).fract() == 0.0,
        [] => false,
    };
    let joints: Vec<bool> = governed.windows(knots.degree()).map(joint).collect();
    let scale = |row: &[f64]| {
        let at = || row.iter().zip(&joints).filter(|(_, at)| **at);
        // The first joint is the last one too: half of each counts.
        let ends = at().next().into_iter().chain(at().next_back());
        let twice: f64 = ends.map(|(w, _)| 0.5 * w).sum();
        (at().map(|(w, _)| w).sum::<f64>() - twice) / at().count().saturating_sub(1).max(1) as f64
    };
    let columns = knots.point_count().max(1);
    let scales: Vec<f64> = weights.chunks(columns).map(scale).collect();
    if scales.iter().all(|&s| s == 1.0) {
        return Ok(None);
    }
    let even = (weights.chunks(columns).zip(&scales))
        .flat_map(|(row, s)| row.iter().map(move |w| w / s))
        .collect();
    let points = wires.points().to_vec();
    let even = CompatibleCurves::new(knots.clone(), wires.count(), points, Some(even))?;
    Ok(Some(even))
}

/// Whether a section of `wires` has weights that differ along it. Weights all alike, as a copy of a
/// line can carry, draw what the points alone do.
///
/// The spacing jumps here: poles far off a curve space it by themselves where its weights are alike and
/// by the curve where they are not, by however little. Solidcore's does too, at any difference at all;
/// here it is more than the rounding of [`ALIKE`].
fn curved(wires: &CompatibleCurves<3>) -> bool {
    let columns = wires.knot_vector().point_count().max(1);
    wires.weights().is_some_and(|w| {
        w.chunks(columns).any(|row| {
            // (the least against the greatest: against the first it would go by where the section starts)
            let [least, most] = row.iter().fold([f64::INFINITY, 0.0], |[least, most], &w| {
                [w.min(least), w.max(most)]
            });
            most / least - 1.0 > ALIKE
        })
    })
}

/// The chord lengths of the [module](self) between points on `wires`: at the mean of the knots each
/// control point is governed by, and halfway from each of those places to the next.
///
/// After solidcore at commit ad0b97bd24, `solidcore-kernel/src/nurbs/srf_adv/p4.rs`
/// (`skin_sample_grid`).
// perf: a point of every section at up to twice its control points' number, once a loft.
fn on_the_curves(
    wires: &CompatibleCurves<3>,
    closed: bool,
    meter: &mut Meter<'_>,
    stop: &Stop,
) -> Result<Vec<f64>, LoftError> {
    let bad = |_| LoftError::Defect(LoftDefect::Matching);
    let knots = wires.knot_vector();
    let (start, end) = knots.ends();
    let degree = knots.degree();
    let governed = knots.knots().get(1..).unwrap_or_default();
    let mut at: Vec<f64> = Vec::with_capacity(2 * knots.point_count());
    for near in governed.windows(degree).take(knots.point_count()) {
        let u = (near.iter().sum::<f64>() / degree as f64).clamp(start, end);
        if let Some(&before) = at.last()
            && u > before
        {
            at.push(f64::midpoint(before, u));
        }
        at.push(u);
    }
    if closed && let Some(last) = at.last_mut() {
        // (the pieces are a knot of 1 long: [`last_start`])
        *last = (end - 1.0).max(start);
    }
    let mut points = Vec::with_capacity(wires.count() * at.len());
    for curve in (0..wires.count()).filter_map(|k| wires.curve(k)) {
        for &u in &at {
            meter.step(degree * degree + 1)?;
            let side = if u <= start {
                Approach::Above
            } else {
                Approach::Below
            };
            points.push(curve.point(u, side).map_err(bad)?);
        }
    }
    mean_spacing(&points, at.len(), stop)
}

/// `points`, one for each of `wires`' control points, a closed row's last one replaced by its last
/// piece's start (the [module](self)'s point that counts twice).
fn twice<const D: usize>(
    wires: &CompatibleCurves<3>,
    mut points: Vec<[f64; D]>,
    closed: bool,
) -> Vec<[f64; D]> {
    if closed {
        let twice = last_start(wires.knot_vector());
        for row in points.chunks_exact_mut(wires.knot_vector().point_count()) {
            if let Some(&p) = row.get(twice)
                && let Some(end) = row.last_mut()
            {
                *end = p;
            }
        }
    }
    points
}

/// The mean of the chord lengths down the `columns` of the rows `points`, a column that stands still
/// left out: what [`grid_parameters`] gives across the rows, a column at a time, with `stop` polled at
/// each. That one fits along the rows too, which is not needed here, and fails with
/// [`FitError::ZeroLength`] where every row stands still; this one does not read them.
fn mean_spacing<const D: usize>(
    points: &[[f64; D]],
    columns: usize,
    stop: &Stop,
) -> Result<Vec<f64>, LoftError> {
    let bad = |cause| {
        let axis = ParamAxis::U;
        LoftError::Defect(LoftDefect::Fit(SurfaceFitError::Fit { axis, cause }))
    };
    let (mut sum, mut used) = (Vec::new(), 0_usize);
    for j in 0..columns {
        stop.check().map_err(LoftError::Stopped)?;
        let column: Vec<[f64; D]> = points.iter().skip(j).step_by(columns).copied().collect();
        match parameters(&column, Param::ChordLength) {
            Ok(t) => {
                sum.resize(t.len(), 0.0);
                for (s, x) in sum.iter_mut().zip(&t) {
                    *s += x;
                }
                used += 1;
            }
            Err(FitError::ZeroLength) => {}
            Err(cause) => return Err(bad(cause)),
        }
    }
    if used == 0 {
        return Err(bad(FitError::ZeroLength));
    }
    Ok(sum.iter().map(|s| s / used as f64).collect())
}

/// The skin at the given parameters, of the given degree across, whose first and last ends, as asked,
/// leave toward their
/// neighbouring sections ([`skin_chord_ends`](super::build::skin_chord_ends)), for a loft whose
/// ends are free.
pub(super) type ChordEnds<'a> =
    dyn FnMut(&[f64], [bool; 2], usize) -> Result<Skinned<3>, LoftError> + 'a;

/// What a loft with free ends may do besides the plain skin.
pub(super) struct FreeEnds<'a> {
    /// Leave its end sections by a chord.
    pub(super) leave: &'a mut ChordEnds<'a>,
    /// The degree of that skin.
    pub(super) degree: usize,
    /// The balance to read the curves from ([`LoftRules::curve_spacing`]) and to look from whether
    /// the wall runs through itself. `None`: neither is done.
    pub(super) look: Option<&'a mut Budget>,
    /// Whether the wall may be made again then ([`remade`]), and its ends leave by a cubic
    /// ([`LoftRules::cubic_ends`]). Else it isn't looked at.
    pub(super) cubic: bool,
}

/// The slab between the first and the last of three or more parallel planes, the others between
/// them in order.
struct Slab {
    origin: Point3,
    /// The first plane's unit normal.
    n: Vec3,
    /// The last plane's height, of either sign.
    last: f64,
    /// Each plane's height over the last's.
    heights: Vec<f64>,
    /// A point and the outward unit normal of each end plane, the first's and the last's own
    /// (each within [`PARALLEL_PLANES`] of `n`; a section that is a point takes `n`).
    ends: [(Point3, Vec3); 2],
}

impl Slab {
    fn stack(&self) -> Stack<'_> {
        Stack {
            origin: self.origin,
            unit: self.n,
            last: self.last,
            heights: &self.heights,
        }
    }

    /// `None` for fewer planes, planes not parallel, and planes not strictly in order.
    fn of(planes: &[SectionPlane]) -> Option<Self> {
        if planes.len() < FEWEST {
            return None;
        }
        let &(origin, _) = planes.first()?;
        let n: Vec3 = planes.iter().find_map(|&(_, n)| n)?.normalized()?.into();
        let h: Vec<f64> = planes
            .iter()
            .map(|&(p, m)| {
                m.is_none_or(|m| m.cross(n).length() < PARALLEL_PLANES * m.length())
                    .then(|| (p - origin).dot(n))
            })
            .collect::<Option<_>>()?;
        let last = *h.last()?;
        let toward = if last < 0.0 { -n } else { n };
        let &(end, m) = planes.last()?;
        let m: Vec3 = m.and_then(Vec3::normalized).map_or(toward, Into::into);
        let m = if m.dot(toward) < 0.0 { -m } else { m };
        let ordered = h.windows(2).all(|w| matches!(w, [a, b] if b > a))
            || h.windows(2).all(|w| matches!(w, [a, b] if b < a));
        (ordered && last.is_finite()).then(|| Self {
            origin,
            n,
            last,
            heights: h.iter().map(|x| x / last).collect(),
            ends: [(origin, -toward), (end, m)],
        })
    }

    /// An interval holding how far beyond either end plane a point in the box `p` lies (the
    /// larger of its signed distances past them, negative inside).
    fn beyond(&self, p: &[Ivl; 3]) -> Ivl {
        let [a, b] = self.ends.map(|(o, n)| {
            let [x, y, z] = p;
            (*x - Ivl::from(o.x)) * Ivl::from(n.x)
                + (*y - Ivl::from(o.y)) * Ivl::from(n.y)
                + (*z - Ivl::from(o.z)) * Ivl::from(n.z)
        });
        Ivl::new(a.lo.max(b.lo), a.hi.max(b.hi))
    }

    /// Whether the skin `level` (at the heights) is proved to lie within `zone` of the slab, to
    /// reach less far out of it and of the box `(lo, hi)` than `chords` (at the chord lengths)
    /// reaches out of the slab at a point of its own, and to be regular (the [module](self)'s
    /// "Proved closer"; the pin's `SectionPlanes::certified_closer`). Read on the certified
    /// hulls of each surface's Bézier patches cut into eighths across the sections; `false` is
    /// no answer.
    ///
    /// # Errors
    ///
    /// [`LoftError::Stopped`] once `stop` is set during the regularity proof.
    fn certified_closer(
        &self,
        chords: &NurbsSurface<3>,
        level: &NurbsSurface<3>,
        (lo, hi): (Point3, Point3),
        zone: f64,
        stop: &Stop,
    ) -> Result<bool, LoftError> {
        let Some(hulls) = strip_hulls(level) else {
            return Ok(false);
        };
        let mut reach = 0.0_f64;
        for p in hulls.iter().flat_map(Hull::points) {
            let past = self.beyond(p).hi;
            if past.is_nan() || past > zone {
                return Ok(false);
            }
            let [x, y, z] = p;
            reach = reach
                .max(past)
                .max(outside(*x, lo.x, hi.x))
                .max(outside(*y, lo.y, hi.y))
                .max(outside(*z, lo.z, hi.z));
        }
        let bound = reach.max(zone);
        // A corner control point of a Bézier patch is a point of the surface.
        let witnessed = strip_hulls(chords).is_some_and(|hulls| {
            hulls.iter().any(|h| {
                corners_of(h.points().len(), chords)
                    .into_iter()
                    .filter_map(|k| h.points().get(k))
                    .any(|p| self.beyond(p).lo > bound)
            })
        });
        if !witnessed {
            return Ok(false);
        }
        match sound(level, zone, stop) {
            Ok(sound) => Ok(sound),
            Err(NurbsSurfaceError::Stopped(s)) => Err(LoftError::Stopped(s)),
            Err(_) => Ok(false),
        }
    }

    /// Whether the skin `s` of `wires` at `v` is proved to come back through its first or its last
    /// section: to have a point off that section's row, in its plane and inside it by more than
    /// `zone`. Looked for on the isocurves at the knots along the sections and midway between
    /// them; `false` is no answer.
    ///
    /// The sections are in order, so an isocurve that leaves the slab beside an end section meets
    /// the section's plane again before the next one.
    fn crosses(
        &self,
        wires: &CompatibleCurves<3>,
        s: &NurbsSurface<3>,
        v: &[f64],
        zone: f64,
    ) -> bool {
        let (&[v0, v1, ..], &[.., w1, w0]) = (v, v) else {
            return false;
        };
        let ends = [(0, 0.0, v0, v1), (wires.count() - 1, self.last, w0, w1)];
        let mut us = s.knots(ParamAxis::U).to_vec();
        us.dedup();
        let middles: Vec<f64> = us
            .windows(2)
            .filter_map(|w| Some(f64::midpoint(*w.first()?, *w.last()?)))
            .collect();
        us.extend(middles);
        us.into_iter().any(|u| {
            let Ok(iso) = s.iso(ParamAxis::U, u) else {
                return false;
            };
            ends.iter().any(|&(end, height, at, next)| {
                wires.curve(end).is_some_and(|section| {
                    self.back(&iso, height, [at, next])
                        .into_iter()
                        .flatten()
                        .any(|p| inside(&section, p, self.n, zone))
                })
            })
        })
    }

    /// Where `iso`, which is on the end plane at `height` at `at`, meets that plane again before
    /// `next`, around a part outside the slab found by halving from midway toward `at`: the
    /// crossing on `next`'s side, and the one on `at`'s side when `iso` comes back inside before
    /// `at` (a part outside that does not start at `at`, but whose way back can still cross the
    /// end section).
    fn back(&self, iso: &NurbsCurve<3>, height: f64, [at, next]: [f64; 2]) -> [Option<Point3>; 2] {
        let on = |v: f64| {
            let p = Point3::from_array(iso.point(v, Approach::Above).ok()?);
            Some((p, (p - self.origin).dot(self.n) - height))
        };
        let Some((_, within)) = on(next) else {
            return [None, None];
        };
        let Some(out) = leaving(&on, within, at, f64::midpoint(at, next)) else {
            return [None, None];
        };
        // perf: up to HALVINGS more points per isocurve and end, only for skins that leave the slab.
        let near = leaving(&on, -within, at, f64::midpoint(at, out));
        [
            cross(&on, within, out, next),
            near.and_then(|inner| cross(&on, within, out, inner)),
        ]
    }

    /// How far outside the slab `p` is, 0 within it.
    fn outside(&self, p: Point3) -> f64 {
        let h = (p - self.origin).dot(self.n);
        out(h, self.last.min(0.0), self.last.max(0.0))
    }

    /// Whether a control point of `s` is farther than `zone` outside the slab.
    fn left_by(&self, s: &NurbsSurface<3>, zone: f64) -> bool {
        points(s).any(|p| self.outside(p) > zone)
    }

    /// Which of the two end planes some control point of `s` between its first and last rows
    /// across the sections lies behind: its signed distance past that plane, along the plane's
    /// outward normal, is positive (both, for a weight that is not positive or a distance that
    /// is not a number), with no tolerance (the pin's `SectionPlanes::behind`). The first and
    /// last rows are the end sections' own control points: with neither plane behind an
    /// interior one, the skin, in the hull of its control points, reaches no farther behind
    /// either plane than its end sections do.
    fn behind(&self, s: &NurbsSurface<3>) -> [bool; 2] {
        if s.weights()
            .is_some_and(|w| w.points().iter().any(|&w| w.is_nan() || w <= 0.0))
        {
            return [true, true];
        }
        let net = s.points();
        let interior = 1..net.ncols().saturating_sub(1);
        let mut behind = [false, false];
        for row in net.rows() {
            for p in row.get(interior.clone()).unwrap_or_default() {
                let p = Point3::from_array(*p);
                for (out, &(o, n)) in behind.iter_mut().zip(&self.ends) {
                    let beyond = n.dot(p - o);
                    *out |= beyond.is_nan() || beyond > 0.0;
                }
            }
        }
        behind
    }

    /// The farthest a control point of `s` is outside the slab or, on one axis, outside the box
    /// between the corners `lo` and `hi`.
    fn reach(&self, s: &NurbsSurface<3>, (lo, hi): (Point3, Point3)) -> f64 {
        points(s).fold(0.0, |far: f64, p| {
            far.max(self.outside(p))
                .max(out(p.x, lo.x, hi.x))
                .max(out(p.y, lo.y, hi.y))
                .max(out(p.z, lo.z, hi.z))
        })
    }
}

/// The eighths of a skin's span across the sections (`v`) at which [`strip_hulls`] cuts its
/// patches: a cubic can dip and come back within the first quarter (the pin's `skin_strips`).
const STRIPS: u32 = 8;

/// The certified hulls of `s`'s Bézier patches, each cut at the [`STRIPS`] across the sections;
/// `None` where one has none (a weight not proved positive, a value not finite).
fn strip_hulls(s: &NurbsSurface<3>) -> Option<Vec<Hull>> {
    let surface = Surface::Nurbs(Arc::new(s.clone()));
    let d = s.domain();
    let (v0, v1) = (d.y_min(), d.y_max());
    let at = |k: u32| v0 + (v1 - v0) * f64::from(k) / f64::from(STRIPS);
    let mut out = Vec::new();
    for patch in surface.bezier_patches()? {
        for k in 0..STRIPS {
            let strip = Extent2d::from_bounds(d.x_min(), at(k), d.x_max(), at(k + 1))?;
            if let Some(part) = patch.clipped(&strip) {
                out.push(part.hull()?);
            }
        }
    }
    Some(out)
}

/// The indices of a Bézier patch's four corner control points in its hull's points
/// (`i (q + 1) + j`), `q` the degree of `s` in `v`.
fn corners_of(count: usize, s: &NurbsSurface<3>) -> [usize; 4] {
    let row = s.degree(ParamAxis::V) + 1;
    let last = count.saturating_sub(1);
    [0, row - 1, last + 1 - row, last]
}

/// An upper bound of how far the interval `x` reaches outside `[lo, hi]`, 0 within it.
fn outside(x: Ivl, lo: f64, hi: f64) -> f64 {
    let below = Ivl::from(lo) - x;
    let above = x - Ivl::from(hi);
    below.hi.max(above.hi).max(0.0)
}

/// The control point at which the last of the curves' pieces, each 1 long, starts.
fn last_start(knots: &KnotVector) -> usize {
    let (_, end) = knots.ends();
    let before = knots.knots().partition_point(|&k| k < end - 1.0);
    before.saturating_sub(1)
}

/// The first of `from` and its halvings toward `at` where `on` has the sign opposite to
/// `side`'s.
fn leaving(
    on: &impl Fn(f64) -> Option<(Point3, f64)>,
    side: f64,
    at: f64,
    from: f64,
) -> Option<f64> {
    let mut t = from;
    for _ in 0..HALVINGS {
        if on(t)?.1 * side < 0.0 {
            return Some(t);
        }
        t = f64::midpoint(at, t);
    }
    None
}

/// Where `on`'s height changes sign between `out`, outside the slab, and `back`, on `within`'s
/// side, by bisection to the last bit.
fn cross(
    on: &impl Fn(f64) -> Option<(Point3, f64)>,
    within: f64,
    mut out: f64,
    mut back: f64,
) -> Option<Point3> {
    loop {
        let mid = f64::midpoint(out, back);
        if mid == out || mid == back {
            return Some(on(mid)?.0);
        }
        if on(mid)?.1 * within < 0.0 {
            out = mid;
        } else {
            back = mid;
        }
    }
}

/// Whether `p`, a point of the plane of normal `n` that holds the closed curve `c`, is proved to
/// be inside `c` and farther than `zone` from it. `false` is no answer.
pub(super) fn inside(c: &NurbsCurve<3>, p: Point3, n: Vec3, zone: f64) -> bool {
    around(c, p, n, zone) == Some(true)
}

/// Whether the closed curve `c` goes round `p` ([`inside`]), where `p` is proved farther than
/// `zone` from it; `None` where that is not proved.
pub(super) fn around(c: &NurbsCurve<3>, p: Point3, n: Vec3, zone: f64) -> Option<bool> {
    match around_for(c, p, n, zone, &mut |_| Ok::<(), Infallible>(())) {
        Ok(within) => within,
        Err(never) => match never {},
    }
}

/// [`around`], telling `spend` how many control points it reads before it reads them: `c`'s own,
/// then those of each half it goes on to. What `spend` refuses with ends the search and is
/// returned.
pub(super) fn around_for<E>(
    c: &NurbsCurve<3>,
    p: Point3,
    n: Vec3,
    zone: f64,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<bool>, E> {
    if !p.is_finite() {
        return Ok(None);
    }
    let turned = winding(c, p, n, zone, HALVINGS, spend)?;
    Ok(turned.map(|t| t.abs() > core::f64::consts::PI))
}

/// The angle `c` turns through about `p`. A piece whose control points are all farther than `zone`
/// to one side of `p` turns through the angle between its ends; any other is halved, unless it
/// starts within the zone. Each piece's control points are told to `spend` first.
fn winding<E>(
    c: &NurbsCurve<3>,
    p: Point3,
    n: Vec3,
    zone: f64,
    halvings: usize,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<f64>, E> {
    spend(c.points().len())?;
    let legs: Vec<Vec3> = c
        .points()
        .iter()
        .map(|&q| Point3::from_array(q) - p)
        .collect();
    let (Some(&a), Some(&b)) = (legs.first(), legs.last()) else {
        return Ok(None);
    };
    if let Some(side) = (a + b).normalized()
        && legs.iter().all(|&q| q.dot(side.into()) > zone)
    {
        return Ok(Some(fmath::atan2(n.dot(a.cross(b)), a.dot(b))));
    }
    if a.length() <= zone {
        return Ok(None);
    }
    let Some(halvings) = halvings.checked_sub(1) else {
        return Ok(None);
    };
    let (lo, hi) = c.knot_vector().ends();
    let Ok((c, d)) = c.split(f64::midpoint(lo, hi)) else {
        return Ok(None);
    };
    let Some(first) = winding(&c, p, n, zone, halvings, spend)? else {
        return Ok(None);
    };
    Ok(winding(&d, p, n, zone, halvings, spend)?.map(|second| first + second))
}

/// How far `x` is outside `[lo, hi]`, 0 within it.
fn out(x: f64, lo: f64, hi: f64) -> f64 {
    (lo - x).max(x - hi).max(0.0)
}

fn points(s: &NurbsSurface<3>) -> impl Iterator<Item = Point3> + '_ {
    s.points().rows().flatten().copied().map(Point3::from_array)
}

/// The least and greatest corners of the box of `points`.
fn corners(points: &[[f64; 3]]) -> (Point3, Point3) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for q in points {
        for ((l, h), &x) in lo.iter_mut().zip(&mut hi).zip(q) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    (Point3::from_array(lo), Point3::from_array(hi))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use core::sync::atomic::{AtomicUsize, Ordering};

    use scx_nurbs_surface::fit::Edge;
    use scx_nurbs_surface::skin::{Skin, skin};

    use super::super::build::skin_chord_ends;
    use super::*;

    type P = [f64; 3];

    const ZONE: f64 = 1e-5;
    /// Three sections, each from its point to 1 along x: their box is 2 by 0 by 10.
    const SECTIONS: [P; 3] = [[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 0.0, 10.0]];
    const LEVEL: [f64; 3] = [0.0, 0.1, 1.0];
    const STILL: P = [0.0; 3];
    /// 1 above the last plane.
    const FAR: P = [0.0, 0.0, 1.0];

    fn knots() -> KnotVector {
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap()
    }

    /// The flat surface over the sections' box, its last corner moved by `by`.
    fn moved(by: P) -> Skinned<3> {
        let corner = [2.0 + by[0], by[1], 10.0 + by[2]];
        let points = vec![STILL, [2.0, 0.0, 0.0], [0.0, 0.0, 10.0], corner];
        let net = Net::new(2, 2, points).unwrap();
        Skinned {
            surface: NurbsSurface::new(knots(), knots(), net, None).unwrap(),
            through: 0.0,
        }
    }

    /// The parameters taken and the skins made, where the first skin has its corner moved by
    /// `first` and the second by `second`, or fails.
    fn taken(planes: Option<&[SectionPlane]>, first: P, second: Option<P>) -> (Vec<f64>, usize) {
        let points = SECTIONS
            .iter()
            .flat_map(|&[x, y, z]| [[x, y, z], [x + 1.0, y, z]]);
        let wires = CompatibleCurves::new(knots(), 3, points.collect(), None).unwrap();
        let mut count = 0;
        let ((v, made, _), _) = skinned(
            &wires,
            planes,
            false,
            LoftRules::as_saved(),
            ZONE,
            |_| {
                count += 1;
                let by = if count == 1 { Some(first) } else { second };
                by.map(moved).ok_or(LoftError::Defect(LoftDefect::Matching))
            },
            None,
            &Stop::new(),
        )
        .unwrap();
        let kept = if v == LEVEL { second.unwrap() } else { first };
        assert_eq!(made, moved(kept));
        (v, count)
    }

    fn chords() -> Vec<f64> {
        let (a, b) = (2.0_f64.sqrt(), 82.0_f64.sqrt());
        vec![0.0, a / (a + b), 1.0]
    }

    fn level(heights: &[f64]) -> Vec<SectionPlane> {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let at = |&h: &f64| (Point3::new(0.0, 0.0, h), Some(z));
        heights.iter().map(at).collect()
    }

    /// Whether the heights of `planes` are tried for a skin that leaves the slab.
    fn tried(planes: &[SectionPlane]) -> bool {
        let (v, count) = taken(Some(planes), FAR, Some(STILL));
        assert_eq!(count == 2, v != chords());
        count == 2
    }

    /// Weighted, the spacing is `grid_parameters`' own bit for bit, on points with weights too, and is
    /// not read once stopped.
    #[test]
    fn the_weighted_spacing_is_the_grids_and_polls() {
        let row = |z: f64, w: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[z, 0.1, z], [3.7, 5.3 + z, z], [7.0, 0.3 * z, 1.1 * z]];
            NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0])).unwrap()
        };
        let rows = [row(0.0, 0.7), row(3.3, 0.9), row(4.1, 0.6)];
        let wires = CompatibleCurves::from_curves(&rows).unwrap();
        let rules = LoftRules::as_saved().with_weighted_spacing(true);
        let points = rows.iter().flat_map(|r| {
            let weights = r.weights().unwrap();
            let point = |(p, &w): (&P, &f64)| [w * p[0], w * p[1], w * p[2], w];
            r.points()
                .iter()
                .zip(weights)
                .map(point)
                .collect::<Vec<_>>()
        });
        let net = Net::new(3, 3, points.collect()).unwrap();
        let grid = grid_parameters(&net, Param::ChordLength).unwrap().0;
        let stop = Stop::new();
        assert_eq!(chord_lengths(&wires, false, rules, &stop).unwrap(), grid);
        // Points on the curves are paid for, a unit short is out of budget, and a stop is a stop.
        let on = |limit: Option<u64>, stop: &Stop| {
            let mut budget = limit.map_or_else(Budget::unlimited, Budget::new);
            let mut meter = Meter::new(&mut budget, stop);
            let v = on_the_curves(&wires, false, &mut meter, stop)?;
            meter.settle()?;
            Ok::<_, LoftError>((v, budget.used()))
        };
        let (v, cost) = on(None, &stop).unwrap();
        assert!(cost > 0 && v != grid);
        assert_eq!(on(Some(cost), &stop).unwrap(), (v, cost));
        assert!(matches!(
            on(Some(cost - 1), &stop),
            Err(LoftError::Exhausted(_))
        ));
        // (weights all alike draw what the points alone do)
        assert!(curved(&wires));
        let alike = |w: f64| {
            let rows = rows.clone().map(|r| {
                let points = r.points().to_vec();
                NurbsCurve::new(r.knot_vector().clone(), points, Some(vec![w; 3])).unwrap()
            });
            CompatibleCurves::from_curves(&rows).unwrap()
        };
        assert!(!curved(&alike(1.0)) && !curved(&alike(2.5)));
        stop.set();
        let stopped = chord_lengths(&wires, false, rules, &stop);
        assert!(matches!(stopped, Err(LoftError::Stopped(_))));
        assert!(matches!(on(None, &stop), Err(LoftError::Stopped(_))));
        let both = rules.with_curve_spacing(true);
        let refused = chord_lengths(&wires, false, both, &Stop::new());
        assert_eq!(refused, Err(LoftError::Refused(LoftRefusal::TwoSpacings)));
    }

    #[test]
    fn heights_are_tried_only_past_the_zone_outside_the_slab() {
        let planes = level(&[0.0, 1.0, 10.0]);
        let count = |by| taken(Some(&planes), by, Some(STILL)).1;
        for (by, want) in [
            (STILL, 1),
            ([0.0, 0.0, 0.9 * ZONE], 1),
            ([0.0, 0.0, 1.1 * ZONE], 2),
            ([0.0, 0.0, -10.0 - 0.9 * ZONE], 1),
            ([0.0, 0.0, -10.0 - 1.1 * ZONE], 2),
            // Out of the sections' box sideways is not out of the slab.
            ([50.0, -50.0, 0.0], 1),
        ] {
            assert_eq!(count(by), want, "{by:?}");
        }
    }

    #[test]
    fn heights_are_kept_only_where_they_reach_less_far() {
        let planes = level(&[0.0, 1.0, 10.0]);
        let kept = |second| taken(Some(&planes), FAR, second).0 == LEVEL;
        for (second, want) in [
            ([0.0, 0.0, 0.9], true),
            ([0.0, 0.0, 1.1], false),
            ([0.9, -0.9, 0.0], true),
            ([1.1, 0.0, 0.0], false),
            ([0.0, 1.1, 0.0], false),
            ([0.0, -1.1, 0.0], false),
            ([-3.1, 0.0, 0.0], false),
            // As far is a tie, and the chord lengths keep it.
            (FAR, false),
            ([1.0, 0.0, 0.0], false),
        ] {
            assert_eq!(kept(Some(second)), want, "{second:?}");
        }
    }

    #[test]
    fn heights_that_make_no_skin_leave_the_chord_lengths() {
        let planes = level(&[0.0, 1.0, 10.0]);
        assert_eq!(taken(Some(&planes), FAR, None), (chords(), 2));
    }

    #[test]
    fn heights_need_three_planes_strictly_in_order() {
        assert_eq!(taken(None, FAR, Some(STILL)), (chords(), 1));
        assert!(!tried(&level(&[0.0, 10.0])));
        assert!(tried(&level(&[0.0, 1.0, 10.0])));
        // Down the first normal as well as up it.
        let mut down = level(&[10.0, 9.0, 0.0]);
        for (p, _) in &mut down {
            p.z -= 10.0;
        }
        assert_eq!(Slab::of(&down).unwrap().heights, LEVEL);
        assert!(!tried(&level(&[0.0, 0.0, 10.0])));
        assert!(!tried(&level(&[0.0, 11.0, 10.0])));
        assert!(!tried(&level(&[0.0, -1.0, 10.0])));
        assert!(!tried(&level(&[0.0, f64::NAN, 10.0])));
        assert!(!tried(&level(&[-1e308, 0.0, 1e308])));
    }

    #[test]
    fn planes_are_parallel_within_a_ten_thousandth_of_a_degree() {
        let with = |n: Option<Vec3>| {
            let mut planes = level(&[0.0, 1.0, 10.0]);
            planes[1].1 = n;
            tried(&planes)
        };
        let tilted = |degrees: f64| Some(Vec3::new(degrees.to_radians(), 0.0, 1.0));
        assert!(with(tilted(0.9e-4)));
        assert!(!with(tilted(1.1e-4)));
        assert!(with(tilted(0.9e-4).map(|n| -n * 7.0)));
        assert!(!with(tilted(1.1e-4).map(|n| -n * 7.0)));
        // A section that is a point is on a plane at any angle.
        assert!(with(None));
    }

    #[test]
    fn a_point_is_inside_only_farther_than_the_zone_from_the_curve() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0], [0.0, 0.0]];
        let section = |flip: bool| {
            let mut points = corners.map(|[x, y]| [x, y, 0.0]).to_vec();
            if flip {
                points.reverse();
            }
            let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
        };
        for c in [section(false), section(true)] {
            let holds = |x, y| inside(&c, Point3::new(x, y, 0.0), z, ZONE);
            for (d, want) in [
                (1.0, true),
                (1.1 * ZONE, true),
                (0.9 * ZONE, false),
                (0.0, false),
                (-1.0, false),
            ] {
                assert_eq!(holds(1.3, d), want, "{d}");
                assert_eq!(holds(1.3, 4.0 - d), want, "{d}");
            }
            assert!(!holds(0.0, 0.0) && !holds(f64::NAN, 1.0) && !holds(9.0, 1.0));
            // No section is inside one that is a point.
            let dot = NurbsCurve::new(c.knot_vector().clone(), vec![[1.0, 1.0, 0.0]; 5], None);
            assert!(!inside(&dot.unwrap(), Point3::new(0.0, 0.0, 0.0), z, ZONE));
        }
    }

    /// Circles of radius 20, 18 and 10 at the heights 0, 9.5 and 10: the wall is read, then the one at
    /// the other spacing made and read. A stop set while any skin is made is a stop, and no answer
    /// about the wall, though a wall at the other spacing that fails is let pass.
    #[test]
    fn a_stop_in_the_search_is_a_stop() {
        let half = 0.5_f64.sqrt();
        let circle = |[r, z]: [f64; 2]| {
            let at = [
                [1, 0],
                [1, 1],
                [0, 1],
                [-1, 1],
                [-1, 0],
                [-1, -1],
                [0, -1],
                [1, -1],
                [1, 0],
            ];
            at.map(|[x, y]: [i32; 2]| [f64::from(x) * r, f64::from(y) * r, z])
        };
        let all = [[20.0, 0.0], [18.0, 9.5], [10.0, 10.0]];
        let weights = [1.0, half, 1.0, half, 1.0, half, 1.0, half, 1.0].repeat(3);
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let knots = KnotVector::new(2, knots).unwrap();
        let points = all.map(circle).concat();
        let wires = CompatibleCurves::new(knots, 3, points, Some(weights)).unwrap();
        let planes = all.map(|[_, z]| (Point3::new(0.0, 0.0, z), Some(Vec3::Z)));
        let open = Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        };
        // Sets the stop at the skin of that number, and counts them.
        let run = |stopped: usize, rules: LoftRules| {
            let (stop, count) = (Stop::new(), AtomicUsize::new(0));
            let next = || {
                if count.fetch_add(1, Ordering::Relaxed) + 1 == stopped {
                    stop.set();
                }
            };
            let mut budget = Budget::unlimited();
            let mut leave = |v: &[f64], ends: [bool; 2], degree| {
                next();
                skin_chord_ends(&wires, v, ends, degree)
            };
            let made = skinned(
                &wires,
                Some(&planes),
                true,
                rules,
                ZONE,
                |v| {
                    next();
                    Ok(skin(&wires, v, 2, &open)?)
                },
                Some(FreeEnds {
                    leave: &mut leave,
                    degree: MAX_DEGREE,
                    look: Some(&mut budget),
                    cubic: true,
                }),
                &stop,
            );
            (made.map(|(_, doubt)| doubt.is_some()), count.into_inner())
        };
        // (by the pin's own spacing the wall seen wrong is not the one it would keep: made again)
        for (rules, warned) in [
            (LoftRules::as_saved(), true),
            (LoftRules::for_new_loft(), false),
        ] {
            let (whole, skins) = run(0, rules);
            assert_eq!(whole, Ok(warned));
            assert!(skins >= 2, "{skins}");
            for k in 1..=skins {
                let (got, _) = run(k, rules);
                assert!(matches!(got, Err(LoftError::Stopped(_))), "{k}: {got:?}");
            }
        }
    }
}
