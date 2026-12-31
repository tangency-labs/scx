// Written for solidcorex. Apache-2.0.
// After solidcore at c72e97cac7: `solidcore-sweep/src/sweep/loft_sections/open/space.rs`
// (`space_section_point_nearest`, `space_paired_points`, `space_curve_point`,
// `space_curve_fraction`; SolidCraft #36133).
// Changes: a curve's nearest point is found within its own interval by scx's own certified
// searches, not by chords and golden sections; a planar section among them is read as a planar section
// ([`loft_section_point`]); the pairing reads the skin's own section curves, as
// [`loft_paired_points`](super::loft_paired_points) does. Errors are typed.

//! Points of loft sections in space ([`SpaceSection`]), for an application's handles: a point as
//! a point of a section ([`space_section_point`]), a curve drawn as pieces of equal share read at
//! a fraction and back ([`space_profile_point`], [`space_profile_fraction`]), and the points
//! [`loft_open_space`](super::loft_open_space)'s skin pairs with a point of one section
//! ([`loft_open_space_paired_points`]).
//!
//! A [`SectionPoint`] of a section in space is a curve of it and the fraction of that curve's
//! interval.

use scx_brep::op::Cx;
use scx_curve::{Curve, CurveError, Inversion, PointQuery, Zero};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use super::connect::SectionPoint;
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::mixed::{OpenSection, SpaceSection, matched};
use super::points::{
    CLEARLY, NEAR, beside, heading_at, nearest_on_piece, nearest_within, same_pass, share, side,
    tie,
};
use super::rules::LoftRules;
use super::section::MIN_EDGE;
use crate::PatchSide;
use crate::error::MakeError;

/// The point of a side at the fraction `f` of its interval.
fn point_of(side: &PatchSide, f: f64) -> Point3 {
    let (a, b) = (side.interval.min(), side.interval.max());
    side.curve.point(a + (b - a) * f)
}

/// The point of a curve nearest a point, solved.
struct Foot {
    /// Where it is.
    on: Point3,
    /// How far from the point asked for.
    gap: f64,
    /// The fraction of its side's interval that reads back as it, and how far *that* point is
    /// from the one asked for. `None` where no fraction does ([`held`]).
    fraction: Option<(f64, f64)>,
}

/// How far a point given back may be from the foot solved for near `p`: what the search itself
/// answers to.
fn accuracy(on: Point3, p: Point3) -> f64 {
    NEAR * on.to_vec().length().max(p.to_vec().length()).max(1.0)
}

/// A number in 0 to 1 at which `read` gives `on` within [`accuracy`], and how far the point it
/// gives is from `p`: one of the five [`beside`] `guess`, the nearest to `on`, the first of equal
/// ones. `None` where none does: near a very short span the curve runs farther than that between
/// one double and the next.
fn held(
    guess: f64,
    read: impl Fn(f64) -> Option<Point3>,
    on: Point3,
    p: Point3,
) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64, f64)> = None;
    for f in beside(guess) {
        let Some(q) = read(f) else {
            continue;
        };
        let off = q.distance(on);
        if off <= accuracy(on, p) && best.is_none_or(|b| off < b.0) {
            best = Some((off, f, q.distance(p)));
        }
    }
    best.map(|(_, f, gap)| (f, gap))
}

/// `f` under one work allowance, noted as charged whether `f` answers or not.
fn searched<T>(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &Stop) -> Result<T, LoftError>,
) -> Result<T, LoftError> {
    let mut budget = cx.budget();
    let out = f(&mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    out
}

/// The point of `side`'s interval nearest `p`.
///
/// Where the whole curve's nearest point is on the interval it is the interval's. Where it is
/// not, a line's and a circle's is the nearer end, but the distance along another conic can
/// have a least of its own between the ends: the least of the ends and every foot there
/// ([`PointQuery::Nearest`]). A spline's search is over the interval already.
fn nearest_of(
    side: &PatchSide,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Foot, LoftError> {
    let on: &Extent1d = &side.interval;
    let found = side
        .curve
        .invert_within(p, Some(on), budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(e) => LoftError::Exhausted(e),
            CurveError::Stopped => LoftError::Stopped(Stopped),
            e => LoftError::Defect(LoftDefect::Inversion(e)),
        })?;
    let at = match (&side.curve, found) {
        // A closed kind's foot is within its own period, which need not be the interval's.
        (Curve::Circle(_) | Curve::Ellipse(_), Inversion::Inside(foot)) => {
            let over = (foot.at - on.min()).rem_euclid(core::f64::consts::TAU);
            on.min() + if over > on.length() { 0.0 } else { over }
        }
        (Curve::Ellipse(_) | Curve::Parabola(_) | Curve::Hyperbola(_), Inversion::Outside(_)) => {
            let size = [side.curve.point(on.min()), side.curve.point(on.max()), p]
                .map(|q| q.to_vec().length())
                .into_iter()
                .fold(1.0, f64::max);
            let near = side
                .curve
                .point_solve(*on, PointQuery::Nearest(p), NEAR * size, budget, stop)
                .map_err(LoftError::from)?;
            match near.first().map(|a| a.at) {
                Some(Zero::At(t) | Zero::Near(t)) => t,
                Some(Zero::Along(run)) => run.mid(),
                None => on.min(),
            }
        }
        (curve, found) => curve.foot_within(on, p, found).at,
    };
    // An end the period took for the other: the nearer of what it says and the ends.
    let mut foot = (at, side.curve.point(at));
    for end in [on.min(), on.max()] {
        let q = side.curve.point(end);
        if q.distance(p) < foot.1.distance(p) {
            foot = (end, q);
        }
    }
    let (at, there) = foot;
    let read = |f: f64| Some(point_of(side, f));
    Ok(Foot {
        on: there,
        gap: there.distance(p),
        fraction: held((at - on.min()) / on.length(), read, there, p),
    })
}

/// The point of `section` (number `index` among the loft's, for its refusals) nearest `point`:
/// which curve and the fraction of its interval, and how far the point at that fraction is; the
/// first of curves as near. `None` for a section with no curves.
///
/// # Errors
///
/// [`LoftRefusal::NotFinite`] for a point that is not finite; [`LoftRefusal::PointNotHeld`] where
/// no fraction reads back as the nearest point; those of the curves' inversion.
pub fn space_section_point(
    section: &SpaceSection,
    index: usize,
    point: Point3,
    cx: &mut Cx<'_>,
) -> Result<Option<(SectionPoint, f64)>, MakeError> {
    let Some((segment, foot)) = nearest_side(&section.sides, index, point, cx)? else {
        return Ok(None);
    };
    let (fraction, gap) = foot.fraction.ok_or_else(|| not_held(index, segment))?;
    Ok(Some((SectionPoint { segment, fraction }, gap)))
}

fn not_held(section: usize, segment: usize) -> LoftError {
    LoftError::Refused(LoftRefusal::PointNotHeld { section, segment })
}

/// The side nearest `point` and its point there; the first of sides as near.
fn nearest_side(
    sides: &[PatchSide],
    index: usize,
    point: Point3,
    cx: &mut Cx<'_>,
) -> Result<Option<(usize, Foot)>, LoftError> {
    if !point.is_finite() {
        return Err(LoftError::Refused(LoftRefusal::NotFinite {
            section: index,
        }));
    }
    searched(cx, |budget, stop| {
        let mut best: Option<(usize, Foot)> = None;
        for (segment, side) in sides.iter().enumerate() {
            let foot = nearest_of(side, point, budget, stop)?;
            if best.as_ref().is_none_or(|b| foot.gap < b.1.gap) {
                best = Some((segment, foot));
            }
        }
        Ok(best)
    })
}

/// The point at `fraction` (0 to 1) of a curve drawn as `sides`, end to end: each takes an equal
/// share of the fraction, at its own parameter (as [`profile_point`](super::profile_point) of a
/// planar one).
///
/// # Errors
///
/// [`LoftRefusal::PointOffSection`] (section 0) for no sides or a fraction not in `[0, 1]`;
/// [`LoftRefusal::NotFinite`] for a point that is not finite.
pub fn space_profile_point(sides: &[PatchSide], fraction: f64) -> Result<Point3, LoftError> {
    let off = LoftError::Refused(LoftRefusal::PointOffSection { section: 0 });
    if !(0.0..=1.0).contains(&fraction) {
        return Err(off);
    }
    let (i, t) = share(sides.len(), fraction);
    let p = point_of(sides.get(i).ok_or(off)?, t);
    if p.is_finite() {
        Ok(p)
    } else {
        Err(LoftError::Refused(LoftRefusal::NotFinite { section: 0 }))
    }
}

/// The fraction (0 to 1) of a curve drawn as `sides` nearest `point`, and how far the point at
/// that fraction is: the inverse of [`space_profile_point`], which reads the fraction given as the
/// nearest point. `None` for no sides.
///
/// # Errors
///
/// Those of [`space_section_point`]. [`LoftRefusal::PointNotHeld`] also where the side's own
/// fraction holds the point and one number for the whole curve does not: [`space_section_point`]
/// still answers there.
pub fn space_profile_fraction(
    sides: &[PatchSide],
    point: Point3,
    cx: &mut Cx<'_>,
) -> Result<Option<(f64, f64)>, MakeError> {
    let Some((segment, foot)) = nearest_side(sides, 0, point, cx)? else {
        return Ok(None);
    };
    let (fraction, _) = foot.fraction.ok_or_else(|| not_held(0, segment))?;
    #[allow(clippy::cast_precision_loss)] // a side's number and their count
    let at = (segment as f64 + fraction) / sides.len() as f64;
    let read = |f| space_profile_point(sides, f).ok();
    Ok(Some(
        held(at, read, foot.on, point).ok_or_else(|| not_held(0, segment))?,
    ))
}

/// The point at `fraction` of the drawn curve `segment` of `section`; `None` where it has none.
fn drawn_at(section: &OpenSection, segment: usize, fraction: f64) -> Option<Point3> {
    match section {
        OpenSection::Flat(s) => {
            let p: Point2 = s.segments.get(segment)?.point_at(fraction);
            Some(s.frame.origin() + *s.frame.x() * p.x + *s.frame.y() * p.y)
        }
        OpenSection::Space(s) => Some(point_of(s.sides.get(segment)?, fraction)),
    }
}

/// The points the skin of [`loft_open_space`](super::loft_open_space) through `sections` pairs
/// with `point` on section `section`: one on every section as given, in loft order (`point`
/// itself on its own). The point is found in the columns its own curve is in, and each other
/// section's is at the same parameter of the same column, on a curve that column is made of.
/// `None` where the point is farther than [`MIN_EDGE`] (relative to its size) from its section's
/// curve as the skin takes it, or the skin's point on another section is that far from the curves
/// its column is made of.
/// "Relative to its size" is to the point's distance from the world's origin (1 at least), so the
/// same sections moved away from the origin can have a pair where they had none.
///
/// # Errors
///
/// [`LoftRefusal::PointOffSection`] for a section, curve or fraction not there;
/// [`LoftRefusal::PointNotHeld`] where no fraction reads back as a partner; those of the
/// matching, as [`loft_open_space`](super::loft_open_space)'s.
pub fn loft_open_space_paired_points(
    sections: &[OpenSection],
    section: usize,
    point: SectionPoint,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<SectionPoint>>, MakeError> {
    loft_open_space_paired_points_by(sections, section, point, LoftRules::as_saved(), cx)
}

/// [`loft_open_space_paired_points`] on the skin [`loft_open_space_by`](super::loft_open_space_by)
/// makes by the same `rules`.
///
/// # Errors
///
/// As [`loft_open_space_paired_points`].
pub fn loft_open_space_paired_points_by(
    sections: &[OpenSection],
    section: usize,
    point: SectionPoint,
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<SectionPoint>>, MakeError> {
    rules.check()?;
    let off = || LoftError::Refused(LoftRefusal::PointOffSection { section });
    let own = sections.get(section).ok_or_else(off)?;
    if !(0.0..=1.0).contains(&point.fraction) {
        return Err(off().into());
    }
    let own_at = |fraction: f64| drawn_at(own, point.segment, fraction);
    let at = own_at(point.fraction).ok_or_else(off)?;
    let along = heading_at([0.0, 1.0], point.fraction, own_at);
    let mut budget = cx.budget();
    let rows = matched(sections, rules, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    let rows = rows?;
    let row = rows
        .get(section)
        .ok_or(LoftError::Defect(LoftDefect::Matching))?;
    // The column the point is in, of those made of its own curve, and its place there.
    let mut best: Option<(usize, f64, f64, f64)> = None;
    for (j, of) in row.sources.iter().enumerate() {
        if !of.iter().any(|of| of.curve == point.segment) {
            continue;
        }
        #[allow(clippy::cast_precision_loss)] // a column's number
        let from = j as f64;
        let on = [from, from + 1.0];
        let on_row = |u: f64| {
            let q = row.curve.point(u, side(&row.curve, u)).ok()?;
            Some(Point3::from_array(q))
        };
        let Some(found) = nearest_within(&row.curve, on, at) else {
            continue;
        };
        let knots = row.curve.knot_vector().knots();
        let inside = knots.iter().filter(|&&t| t > on[0] && t < on[1]).count();
        let (u, gap) = same_pass(found, on, inside + 1, at, along, on_row);
        let way = heading_at(on, u, on_row)
            .zip(along)
            .map_or(0.0, |(d, a)| d.dot(a).abs());
        // Of two columns that cross at the point, the one that goes its way.
        let better = best.is_none_or(|(_, _, least, held)| {
            if (gap - least).abs() <= tie(at) && (way - held).abs() > CLEARLY {
                way > held
            } else {
                gap < least
            }
        });
        if better {
            best = Some((j, u, gap, way));
        }
    }
    let Some((j, u, gap, _)) = best else {
        return Ok(None);
    };
    let off_curve =
        |gap: f64, q: Point3| gap.is_nan() || gap > MIN_EDGE * q.to_vec().length().max(1.0);
    if off_curve(gap, at) {
        return Ok(None);
    }
    searched(cx, |budget, stop| {
        let mut out = Vec::with_capacity(sections.len());
        for (k, (s, row)) in sections.iter().zip(&rows).enumerate() {
            if k == section {
                out.push(point);
                continue;
            }
            let q = Point3::from_array(row.curve.point(u, side(&row.curve, u))?);
            // On the column's own side of a joint: across it is another way.
            #[allow(clippy::cast_precision_loss)] // a column's number
            let on = [j as f64, j as f64 + 1.0];
            let along = heading_at(on, u, |u| {
                let q = row.curve.point(u, side(&row.curve, u)).ok()?;
                Some(Point3::from_array(q))
            });
            let mut near: Option<(SectionPoint, f64)> = None;
            for of in row.sources.get(j).into_iter().flatten() {
                let found = match s {
                    OpenSection::Flat(s) => nearest_on_piece(s, k, of.curve, q)?,
                    OpenSection::Space(s) => match s.sides.get(of.curve) {
                        Some(side) => {
                            let foot = nearest_of(side, q, budget, stop)?;
                            Some(foot.fraction.ok_or_else(|| not_held(k, of.curve))?)
                        }
                        None => None,
                    },
                };
                let segment = of.curve;
                let found = found.map(|found| {
                    // (two spans' samples, as the pin's)
                    let drawn = |t: f64| drawn_at(s, segment, t);
                    same_pass(found, [0.0, 1.0], 2, q, along, drawn)
                });
                if let Some((fraction, gap)) = found.filter(|f| near.is_none_or(|n| f.1 < n.1)) {
                    near = Some((SectionPoint { segment, fraction }, gap));
                }
            }
            match near {
                Some((p, gap)) if !off_curve(gap, q) => out.push(p),
                _ => return Ok(None),
            }
        }
        Ok(Some(out))
    })
    .map_err(MakeError::from)
}
