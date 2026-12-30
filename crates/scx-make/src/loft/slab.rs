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
//! **Chord lengths.** The parameters are the mean over the columns of control points. A closed
//! section's first point is also its last, so one point counts twice: the last piece's start, the
//! corner before the first one given, as in the pin.

use core::convert::Infallible;
use std::sync::Arc;

use scx_num::budget::Stop;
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

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::leave::sound;
use super::rules::LoftRules;
use super::scale::{Scale, scale};
use super::slices::{Fault, apart, faulty, sinks};

/// The angle (radians) below which two sections' planes are parallel: the pin's `EFF_ZERO_DEG`,
/// `1e-4` degrees.
const PARALLEL_PLANES: f64 = 1e-4 * core::f64::consts::PI / 180.0;

/// How often an interval or a curve is halved before the search is given up.
pub(super) const HALVINGS: usize = 40;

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
    chord_ends: Option<&mut ChordEnds<'_>>,
    stop: &Stop,
) -> Result<At, LoftError> {
    let v = chord_lengths(wires, closed, rules, stop)?;
    let chords = skin(&v)?;
    // Whether the first section and the last are points.
    let tips = planes.map_or([false; 2], |p| {
        [p.first(), p.last()].map(|e| matches!(e, Some((_, None))))
    });
    let to_point = tips != [false; 2];
    let Some(slab) = planes.and_then(Slab::of) else {
        return Ok((v, chords, None));
    };
    if !slab.left_by(&chords.surface, zone) {
        return Ok((v, chords, None));
    }
    // Heights that make no skin (a rise too small to solve with) leave the first one.
    let Ok(level) = skin(&slab.heights) else {
        return Ok((v, chords, None));
    };
    let sections = corners(wires.points());
    let reach = |s: &Skinned<3>| slab.reach(&s.surface, sections);
    if reach(&level) < reach(&chords)
        || slab.certified_closer(&chords.surface, &level.surface, sections, zone, stop)?
    {
        return Ok((slab.heights, level, None));
    }
    // Free ends whose chord-length net goes behind an end plane leave toward their neighbours
    // instead (the pin's #29644): the ends behind whose planes some interior control row lies.
    // A point is no section to leave by a chord.
    if let Some(leave) = chord_ends.filter(|_| !to_point) {
        let behind = slab.behind(&chords.surface);
        if behind != [false, false] {
            let left = leave(&v, behind)?;
            if slab.crosses(wires, &left.surface, &v, zone) {
                return Err(LoftError::Refused(LoftRefusal::BackThroughEnd));
            }
            return Ok((v, left, None));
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
        return Ok((slab.heights, level, owed));
    }
    if slab.crosses(wires, &chords.surface, &v, zone) {
        return Err(LoftError::Refused(LoftRefusal::BackThroughEnd));
    }
    Ok((v, chords, None))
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

/// The skin at the given parameters whose first and last ends, as asked, leave toward their
/// neighbouring sections ([`skin_chord_ends`](super::build::skin_chord_ends)), for a loft whose
/// ends are free.
pub(super) type ChordEnds<'a> = dyn FnMut(&[f64], [bool; 2]) -> Result<Skinned<3>, LoftError> + 'a;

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
        let (v, made, _) = skinned(
            &wires,
            planes,
            false,
            LoftRules::new(),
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
        let rules = LoftRules::new().with_weighted_spacing(true);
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
        stop.set();
        let stopped = chord_lengths(&wires, false, rules, &stop);
        assert!(matches!(stopped, Err(LoftError::Stopped(_))));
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
}
