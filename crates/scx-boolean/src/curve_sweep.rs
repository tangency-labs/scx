// Written for solidcorex. Apache-2.0.
//! A curve in space swept along one direction, as the sheet faces are split along (#22680,
//! the pin's `geom::curve_sweep` and the patch building of its Split Face with 3D curves; 88
//! `PF25 as built`).
//!
//! - [`sweep_direction`]: the direction to sweep along, given or the mean normal of the faces
//!   at the curve's samples, refused where it runs along the face (within [`ALONG_FACE`]) at
//!   every sample.
//! - [`sweep`]: each piece of a chain of curves as the exact surface its sweep is: a line a
//!   plane strip, an arc about an axis exactly along the sweep a cylinder strip, an arc or
//!   ellipse arc whose plane holds the sweep plane strips of that plane (one per part between
//!   the points where its tangent runs along the sweep, PF2694), any other piece (an arc about
//!   another axis, an ellipse arc, a NURBS curve) its surface of linear extrusion along the
//!   sweep ([`Extrusion`]), over heights that pass the box; a parabola or hyperbola piece its
//!   exact NURBS form's extrusion (the pin's Bezier). An open chain's ends run on along
//!   their tangents until they pass the box across the sweep.
//! - [`loop_turn`]: which way a closed chain's polyline turns about the sweep, so which side
//!   of each sheet is inside it; `None` where its view crosses itself or encloses nothing.
//!
//! Every surface's front is the curve's left as the sweep sees it, the sweep direction
//! crossed with the direction of travel. The pin writes its arcs about other axes as rational
//! Bézier quarter pieces and its pieces in record form; here the curve itself is extruded, the
//! same point set, exact. The sheet is not assembled into a body here: a caller writes the
//! surfaces as a sheet's faces and splits with it ([`split_faces`](crate::split_faces)).

use std::sync::Arc;

use core::f64::consts::{FRAC_PI_2, PI};

use scx_curve::arcs::Arcs;
use scx_curve::{Curve, CurveError};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Extrusion, Plane, Procedural, ProceduralError, Surface};

/// The sine of the smallest angle the sweep direction may make with a face's tangent plane at
/// the curve for the sweep to cut the face across (1 degree). An error `e` square to the face
/// moves the crossing by `e / sin(angle)` along it; the cutoff bounds that growth at
/// `1 / sin 1 deg = 57.3`. A shallower sweep at every sample, down to exactly along the face
/// where the sheet only touches it, runs along the face.
pub const ALONG_FACE: f64 = 0.017_452_406_437_283_512;

/// Most points of a closed polyline [`loop_turn`] checks for crossings (pairs of its edges).
pub const MAX_LOOP_POINTS: usize = 8192;

/// Why a curve is not swept.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepRefusal {
    /// No sample of the curve has a foot on any face, and no direction is given.
    NoFace,
    /// The given direction is zero or not finite, or the face normals at the curve cancel.
    NoDirection,
    /// The direction lies in the face's tangent plane, or within [`ALONG_FACE`] of it, at
    /// every sample: the sheet would touch the face, or cross it where the crossing moves
    /// more than 57 times any error, for the curve's whole length.
    AlongFace,
    /// The chain has no piece.
    NoPieces,
    /// A piece (by index) has a point, a parameter or a size that is not finite, or the box
    /// is not finite.
    NotFinite(usize),
    /// A piece (by index) has no length, or runs along the sweep so its sweep has no area.
    AlongSweep(usize),
    /// An end of an open chain has a tangent along the sweep (or none), so it cannot run on
    /// across it: `0` for the start, `1` for the end.
    EndAlongSweep(usize),
}

/// Why a curve is not swept yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepUnsupported {
    /// A piece (by index) is a parabola or a hyperbola: no extrusion of it is built.
    Generator(usize),
}

/// Why [`sweep`] gave no sheet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SweepError {
    /// The curve has no sweep.
    Refused(SweepRefusal),
    /// Not built yet.
    Unsupported(SweepUnsupported),
}

impl From<SweepRefusal> for SweepError {
    fn from(r: SweepRefusal) -> Self {
        Self::Refused(r)
    }
}

/// A face's point nearest a sample of the curve, and the face's normal there (any length).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Foot {
    /// The face's point.
    pub at: Point3,
    /// The face's normal there.
    pub normal: Vec3,
}

/// A sample of a curve and each face's nearest point to it.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Sample {
    /// The curve's point.
    pub at: Point3,
    /// Each face's foot.
    pub feet: Vec<Foot>,
}

/// The unit direction to sweep a curve along: `given`, or with none the mean of the face
/// normals at the samples, each at the foot nearest its sample (the first of equals).
///
/// # Errors
///
/// [`SweepRefusal::NoFace`] when no sample has a finite foot and no direction is given (a
/// given one then stands); [`SweepRefusal::NoDirection`] for a `given` zero or not finite, or
/// normals that cancel; [`SweepRefusal::AlongFace`] when the direction is within
/// [`ALONG_FACE`] of the face's tangent plane at every sample.
pub fn sweep_direction(samples: &[Sample], given: Option<Vec3>) -> Result<UnitVec3, SweepRefusal> {
    let normals: Vec<UnitVec3> = samples
        .iter()
        .filter_map(|s| {
            s.feet
                .iter()
                .filter(|f| f.at.is_finite() && f.normal.length().is_finite())
                .min_by(|a, b| s.at.distance(a.at).total_cmp(&s.at.distance(b.at)))
                .and_then(|f| f.normal.normalized())
        })
        .collect();
    let stated = |d: Vec3| {
        d.is_finite()
            .then(|| d.normalized())
            .flatten()
            .ok_or(SweepRefusal::NoDirection)
    };
    if normals.is_empty() {
        // No face under the curve to measure against: a given direction stands.
        return given.map_or(Err(SweepRefusal::NoFace), stated);
    }
    let dir = match given {
        Some(d) => stated(d)?,
        None => normals
            .iter()
            .fold(Vec3::ZERO, |sum, n| sum + n.as_vec())
            .normalized()
            .ok_or(SweepRefusal::NoDirection)?,
    };
    if normals
        .iter()
        .all(|n| dir.as_vec().dot(n.as_vec()).abs() < ALONG_FACE)
    {
        return Err(SweepRefusal::AlongFace);
    }
    Ok(dir)
}

/// A piece of a chain: a curve over a part of its parameter, run from `span.min()` to
/// `span.max()`.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    /// The curve.
    pub curve: Curve,
    /// The part of it.
    pub span: Extent1d,
}

impl Piece {
    fn start(&self) -> Point3 {
        self.curve.point(self.span.min())
    }

    fn end(&self) -> Point3 {
        self.curve.point(self.span.max())
    }
}

/// One piece's sweep: a surface whose front is the curve's left, and the part of its `u` and
/// `v` the sheet covers (`None`: without end, as a plane's or cylinder's run along the sweep).
#[derive(Debug, Clone, PartialEq)]
pub struct Swept {
    /// The surface.
    pub surface: Surface,
    /// Its `u` the sheet covers.
    pub u: Option<Extent1d>,
    /// Its `v` the sheet covers.
    pub v: Option<Extent1d>,
}

/// The chain `pieces` (each piece's end the next one's start) swept along the unit `dir`
/// across the box `reach`: one [`Swept`] per piece, in order, and for an open chain whose end
/// piece is not a line a line before it or after it. A circle or ellipse extruded over more
/// than a turn of quarter arcs gives one per turn; one whose plane holds `dir` gives one plane
/// strip per part between its folds ([`flat_strips`]). An open chain's ends run on along their
/// tangents until they have passed the box across the sweep (an end line is lengthened);
/// a chain whose last end is within a billionth of its size of its start ([`closes`]) is
/// closed.
///
/// # Errors
///
/// [`SweepRefusal`] (`Refused`): no pieces, numbers not finite, a piece of no length or along
/// `dir`, an open end whose tangent runs along `dir`. [`SweepUnsupported::Generator`] is not
/// reached: a parabola or hyperbola piece is extruded as its exact form.
pub fn sweep(pieces: &[Piece], dir: UnitVec3, reach: &Extent3d) -> Result<Vec<Swept>, SweepError> {
    let (Some(first), Some(last)) = (pieces.first(), pieces.last()) else {
        return Err(SweepRefusal::NoPieces.into());
    };
    if !(reach.min().is_finite() && reach.max().is_finite()) {
        return Err(SweepRefusal::NotFinite(0).into());
    }
    for (i, p) in pieces.iter().enumerate() {
        if !(p.span.min().is_finite()
            && p.span.max().is_finite()
            && p.start().is_finite()
            && p.end().is_finite())
        {
            return Err(SweepRefusal::NotFinite(i).into());
        }
    }
    let d = dir.as_vec();
    let (s0, s1) = (first.start(), last.end());
    // Each open end's point past the box: `before` the start, `after` the end.
    let mut ends: [Option<Point3>; 2] = [None, None];
    if !closes(s0, s1) {
        let far = reach_past(reach, s0).max(reach_past(reach, s1));
        let t0 = first.curve.jet::<1>(first.span.min(), Approach::Above).d[0];
        let t1 = last.curve.jet::<1>(last.span.max(), Approach::Below).d[0];
        ends = [
            Some(run_on_across(s0, t0, d, -far).ok_or(SweepRefusal::EndAlongSweep(0))?),
            Some(run_on_across(s1, t1, d, far).ok_or(SweepRefusal::EndAlongSweep(1))?),
        ];
    }
    let n = pieces.len();
    let mut out = Vec::with_capacity(n + 2);
    // A non-line first piece gets a line from its run-on point; a line is lengthened.
    let lead = ends[0].filter(|_| !matches!(first.curve, Curve::Line(_)));
    if let Some(a) = lead {
        out.push(line_strip(a, s0, d).ok_or(SweepRefusal::AlongSweep(0))?);
    }
    for (i, p) in pieces.iter().enumerate() {
        let strip = match &p.curve {
            Curve::Line(_) => {
                let a = if i == 0 { ends[0] } else { None };
                let b = if i + 1 == n { ends[1] } else { None };
                let (a, b) = (a.unwrap_or_else(|| p.start()), b.unwrap_or_else(|| p.end()));
                Some(line_strip(a, b, d).ok_or(SweepRefusal::AlongSweep(i))?)
            }
            Curve::Circle(c) => arc_strip(c, p.span, dir),
            _ => None,
        };
        match (strip, conic_axes(&p.curve)) {
            (Some(s), _) => out.push(s),
            // Decided up front from the conic's plane: the extrusion would be refused as flat.
            (None, Some((_, a, b))) if Extrusion::conic_runs_flat(a, b, d) => {
                flat_strips(p, (a, b), d, i, &mut out)?;
            }
            (None, _) => match &p.curve {
                Curve::Parabola(_) | Curve::Hyperbola(_) => {
                    extruded(&open_conic_form(p, i)?, d, reach, i, &mut out)?;
                }
                _ => extruded(p, d, reach, i, &mut out)?,
            },
        }
    }
    let tail = ends[1].filter(|_| !matches!(last.curve, Curve::Line(_)));
    if let Some(b) = tail {
        out.push(line_strip(s1, b, d).ok_or(SweepRefusal::AlongSweep(n - 1))?);
    }
    Ok(out)
}

/// One curve over `span` swept along the unit `dir` with no run-on, where its sweep is a
/// quadric strip: a line's plane strip ([`sweep`]'s, `u` along `dir` without end and `v`
/// over the line's run across it), or an arc's cylinder strip when its axis runs exactly
/// along `dir` (`u` over its angles, `v` without end). `None` for any other curve, whose
/// sweep is an extrusion, and for a line of no length or along `dir`.
#[must_use]
pub fn exact_strip(curve: &Curve, span: Extent1d, dir: UnitVec3) -> Option<Swept> {
    match curve {
        Curve::Line(_) => line_strip(
            curve.point(span.min()),
            curve.point(span.max()),
            dir.as_vec(),
        ),
        Curve::Circle(c) => arc_strip(c, span, dir),
        _ => None,
    }
}

/// The line from `a` to `b` swept along the unit `dir`: the plane through `a` whose `u` runs
/// along `dir` and `v` along the line's part square to it, over `v` in `[0, length]` and every
/// `u`; its normal `dir x v` is the line's left. `None` for no length, a line within 1e-9
/// radians of `dir`, or numbers not finite.
fn line_strip(a: Point3, b: Point3, dir: Vec3) -> Option<Swept> {
    let (whole, t) = (b - a).length_and_unit()?;
    let t = t.as_vec();
    if !(whole.is_finite() && a.is_finite()) || t.cross(dir).length() <= 1e-9 {
        return None;
    }
    // Square to the sweep, so the plane's axes are square.
    let (_, v) = (t - dir * t.dot(dir)).length_and_unit()?;
    let length = (b - a).dot(v.as_vec());
    if !(length > 0.0 && length.is_finite()) {
        return None;
    }
    let frame = Frame::new(a, dir.cross(v.as_vec()), dir)?;
    Some(Swept {
        surface: Surface::Plane(Plane::new(frame)),
        u: None,
        v: Some(Extent1d::new(0.0, length)?),
    })
}

/// The arc `c` over `span` swept along `dir` when its axis runs exactly along `dir` (their
/// cross product zero): its cylinder over the arc's angles and every height, turned so its
/// front is the arc's left. `None` at any other angle, however small: a cylinder about an axis
/// off `dir` by `a` drifts `t sin a` from the sheet at sweep distance `t`, so the arc is
/// extruded instead, which is exact at any angle.
fn arc_strip(c: &scx_curve::Circle, span: Extent1d, dir: UnitVec3) -> Option<Swept> {
    let f = c.frame();
    if f.z().as_vec().cross(dir.as_vec()) != Vec3::ZERO || span.max() - span.min() > TURN {
        return None;
    }
    // The frame the arc turns counter-clockwise about, so the arc's angle is the cylinder's.
    let z = f.z().as_vec() * c.sense().sign();
    let frame = Frame::new(f.origin(), z, f.x().as_vec())?;
    // The travel is `z x radial`; its left, `dir x travel`, is `-radial (dir . z)`: outward
    // where `dir . z` is negative.
    let sense = if dir.as_vec().dot(z) < 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let cyl = Cylinder::new(frame, c.radius(), sense).ok()?;
    let u = |t: f64| cyl.from_step(Point2::new(t, 0.0)).x;
    let u = Extent1d::new(u(span.min()), u(span.max()))?;
    Some(Swept {
        surface: Surface::Cylinder(cyl),
        u: Some(u),
        v: None,
    })
}

/// A circle's or ellipse's centre and axes as it states its points, `o + a cos t + b sin t` at
/// the angle `t` (`b` turned by its sense); `None` for any other curve.
fn conic_axes(curve: &Curve) -> Option<(Point3, Vec3, Vec3)> {
    match curve {
        Curve::Circle(c) => {
            let (f, r) = (c.frame(), c.radius().mm());
            let b = r * c.sense().sign();
            Some((f.origin(), f.x().as_vec() * r, f.y().as_vec() * b))
        }
        Curve::Ellipse(e) => {
            let f = e.frame();
            let b = e.semi_y().mm() * e.sense().sign();
            Some((
                f.origin(),
                f.x().as_vec() * e.semi_x().mm(),
                f.y().as_vec() * b,
            ))
        }
        _ => None,
    }
}

/// The conic piece `p` (index `i`), `o + a cos t + b sin t` in a plane that holds the unit
/// `dir` ([`Extrusion::conic_runs_flat`]), swept along `dir`: its sweep is the part of that
/// plane its points' runs across `dir` cover, and each part of it between folds (the angles
/// where its tangent runs along `dir`, so its run across turns back) covers exactly its
/// chord's strip, the chord's [`line_strip`], front and all.
///
/// Why: across `dir` the conic runs `g(t) = (a.w) cos t + (b.w) sin t` (`w` square to `dir`
/// in the plane), whose turns `g' = 0` are the folds, `pi` apart. Between two of them `g` is
/// monotone, so the part's points sweep the band of the plane from `g` at its start to `g` at
/// its end, which is the chord's strip; and its travel crosses `dir` the chord's way, so its
/// left as the sweep sees it, `dir x C'`, is the chord's. Parts on two sides of a fold cover
/// the fold's side of the band twice with opposite fronts, as the sheet the conic sweeps is
/// folded there.
///
/// A part with no area is left out: one whose points lie within a billionth of its size
/// (plus a unit) of the line along `dir` through its start, the pin's test for a sweep with
/// no area (`geom::curve_sweep::extruded_rows`). Its run across is read from `g` in closed
/// form, not from its rounded ends, which near a fold differ across by less than their
/// rounding. Only a part ending at a fold can be so thin (the parts between two folds run
/// `2 |a.w, b.w|` across), and its band then lies inside its neighbour's past the same fold
/// where that part runs longer (`g` runs monotone away from a fold, so the longer part runs
/// further across), and otherwise passes it by less than its own width.
///
/// # Errors
///
/// [`SweepRefusal::AlongSweep`] when no part has area, or a part with area has a chord
/// within 1e-9 radians of `dir` ([`line_strip`]); [`SweepRefusal::NotFinite`] for more than
/// a billion folds.
fn flat_strips(
    p: &Piece,
    (a, b): (Vec3, Vec3),
    dir: Vec3,
    i: usize,
    out: &mut Vec<Swept>,
) -> Result<(), SweepError> {
    let w = a
        .cross(b)
        .cross(dir)
        .normalized()
        .ok_or(SweepRefusal::AlongSweep(i))?
        .as_vec();
    // g(t) = r cos(t - fold): its turns at `fold + k pi`.
    let (ga, gb) = (a.dot(w), b.dot(w));
    let (r, fold) = (fmath::hypot(ga, gb), fmath::atan2(gb, ga));
    let (t0, t1) = (p.span.min(), p.span.max());
    let (k0, k1) = (
        ((t0 - fold) / PI).floor() + 1.0,
        ((t1 - fold) / PI).ceil() - 1.0,
    );
    if !(r.is_finite() && k0.is_finite() && k1.is_finite() && k1 - k0 < 1e9) {
        return Err(SweepRefusal::NotFinite(i).into());
    }
    // g(to) - g(from) = -2 r sin(mid - fold) sin(half), exact near a fold.
    let across = |from: f64, to: f64| {
        let (mid, half) = (0.5 * (from + to), 0.5 * (to - from));
        (2.0 * r * fmath::sin(mid - fold) * fmath::sin(half)).abs()
    };
    let (mut from, mut k) = (t0, k0);
    let mut any = false;
    loop {
        let to = if k <= k1 { fold + k * PI } else { t1 };
        // A turn computed past the span's end, by rounding, is no turn inside it.
        if to > from && to <= t1 {
            let (s, e) = (p.curve.point(from), p.curve.point(to));
            if across(from, to) > 1e-9 * (1.0 + s.distance(e)) {
                out.push(line_strip(s, e, dir).ok_or(SweepRefusal::AlongSweep(i))?);
                any = true;
            }
            from = to;
        }
        if k > k1 {
            break;
        }
        k += 1.0;
    }
    if any {
        Ok(())
    } else {
        Err(SweepRefusal::AlongSweep(i).into())
    }
}

/// A parabola or hyperbola piece as its exact form over its span (row PF2962, the pin's
/// `make_nurb`: the parabola's quadratic Bezier, the hyperbola's rational quadratic arc), on
/// the same span: the pin sweeps this Bezier, and an extrusion is built of a NURBS curve where
/// none is of an open conic.
fn open_conic_form(p: &Piece, i: usize) -> Result<Piece, SweepRefusal> {
    let form = p.curve.nurbs_over(p.span).map_err(|e| match e {
        CurveError::Degenerate(_) => SweepRefusal::AlongSweep(i),
        _ => SweepRefusal::NotFinite(i),
    })?;
    Ok(Piece {
        curve: Curve::Nurbs(Arc::new(form)),
        span: p.span,
    })
}

/// A turn and the rounding the pin allows past it.
const TURN: f64 = core::f64::consts::TAU + 1e-12;

/// The piece `p` (index `i`) extruded along `-dir` over heights that pass the box `reach`, so
/// `S_u x S_v = G' x (-dir) = dir x G'`, the curve's left: `S(u, v) = G(u) - v dir` for `v` from
/// minus the highest to minus the lowest height along `dir` at which a point of the curve's
/// hull passes a corner of the box. A NURBS piece is one extrusion over its span. A circle's or
/// ellipse's extrusion runs over whole quarter arcs, at most a turn, in the quarter-arc
/// parameter (a turn over `[0, 1]`), so the span is covered by the quarter arcs holding it, a
/// turn at a time, each trimmed in `u` to the span's angles there.
fn extruded(
    p: &Piece,
    dir: Vec3,
    reach: &Extent3d,
    i: usize,
    out: &mut Vec<Swept>,
) -> Result<(), SweepError> {
    // The curve's points' heights along `dir` lie in `[lo, hi]`.
    let (lo, hi) = heights(&p.curve, dir).ok_or(SweepRefusal::NotFinite(i))?;
    let corners = reach.corners().map(|c| c.to_vec().dot(dir));
    let cmin = corners.iter().copied().fold(f64::INFINITY, f64::min);
    let cmax = corners.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // Heights `h` the curve moves by: `cmin - hi ..= cmax - lo`; `v = -h`.
    let v = Extent1d::new(lo - cmax, hi - cmin).ok_or(SweepRefusal::NotFinite(i))?;
    let build = |range: Extent1d| -> Result<Surface, SweepError> {
        let ex = Extrusion::new(&p.curve, range, -dir, v).map_err(|e| match e {
            ProceduralError::Generator { .. } => {
                SweepError::Unsupported(SweepUnsupported::Generator(i))
            }
            ProceduralError::Flat | ProceduralError::ZeroDirection => {
                SweepRefusal::AlongSweep(i).into()
            }
            _ => SweepRefusal::NotFinite(i).into(),
        })?;
        let surface = Procedural::new(ex).map_err(|_| SweepRefusal::NotFinite(i))?;
        Ok(Surface::Procedural(Arc::new(surface)))
    };
    if !matches!(p.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
        out.push(Swept {
            surface: build(p.span)?,
            u: Some(p.span),
            v: Some(v),
        });
        return Ok(());
    }
    let (a0, a1) = (p.span.min(), p.span.max());
    let quarters = |t: f64| t / FRAC_PI_2;
    let (k0, k1) = (quarters(a0).floor(), quarters(a1).ceil());
    // A span of more quarter arcs than this is no sweep of one piece.
    if !(k0.abs() < 1e9 && k1.abs() < 1e9) {
        return Err(SweepRefusal::NotFinite(i).into());
    }
    let arcs = Arcs::turn(1.0);
    let mut k = k0;
    while k < k1 {
        let next = (k + 4.0).min(k1);
        let range =
            Extent1d::new(k * FRAC_PI_2, next * FRAC_PI_2).ok_or(SweepRefusal::NotFinite(i))?;
        let (q0, q1) = (k / 4.0, next / 4.0);
        let u0 = arcs.parameter(a0.max(range.min())).clamp(q0, q1);
        let u1 = arcs.parameter(a1.min(range.max())).clamp(q0, q1);
        if let Some(u) = Extent1d::new(u0, u1).filter(|u| u.max() > u.min()) {
            out.push(Swept {
                surface: build(range)?,
                u: Some(u),
                v: Some(v),
            });
        }
        k = next;
    }
    Ok(())
}

/// The heights along the unit `dir` every point of `curve` lies within: a conic
/// `O + a cos t + b sin t` within `O.dir +- |(a.dir, b.dir)|`, a NURBS curve within its
/// control points' (its weights positive). `None` for a line (unbounded) or a NURBS curve with
/// a weight that is not positive, and for numbers that are not finite.
fn heights(curve: &Curve, dir: Vec3) -> Option<(f64, f64)> {
    let (lo, hi) = match curve {
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let (o, a, b) = conic_axes(curve)?;
            let (m, r) = (o.to_vec().dot(dir), fmath::hypot(a.dot(dir), b.dot(dir)));
            (m - r, m + r)
        }
        Curve::Nurbs(n) => {
            if n.weights().is_some_and(|w| w.iter().any(|w| *w <= 0.0)) {
                return None;
            }
            n.points()
                .iter()
                .map(|q| Vec3::new(q[0], q[1], q[2]).dot(dir))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
                    (l.min(x), h.max(x))
                })
        }
        _ => return None,
    };
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// How far an open chain's end at `from` must run on in a straight line to pass the box from
/// wherever it starts: the box's diagonal and the distance from `from` to its middle.
#[must_use]
pub fn reach_past(reach: &Extent3d, from: Point3) -> f64 {
    (reach.max() - reach.min()).length() + from.distance(reach.mid())
}

/// The point on from `at` along the direction `along` (backward for a negative `far`) that has
/// run `far` square to the sweep `dir`: a tangent square to the sweep runs `far` itself, a
/// steeper one `far / sin(angle to dir)`. `None` for a tangent within 1e-9 radians of `dir`, a
/// zero vector or numbers that are not finite.
#[must_use]
pub fn run_on_across(at: Point3, along: Vec3, dir: Vec3, far: f64) -> Option<Point3> {
    let t = along.normalized()?.as_vec();
    let across = t.cross(dir.normalized()?.as_vec()).length();
    if across.is_nan() || across <= 1e-9 {
        return None;
    }
    let p = at + t * (far / across);
    p.is_finite().then_some(p)
}

/// Whether a chain from `start` to `end` closes on itself: its ends within a billionth of its
/// size from the origin.
#[must_use]
pub fn closes(start: Point3, end: Point3) -> bool {
    start.distance(end) <= 1e-9 * (1.0 + start.to_vec().length())
}

/// The area a closed polyline encloses seen along `dir`: positive counter-clockwise (right
/// hand about `dir`), where the curve's left as the sweep sees it is inside.
#[must_use]
pub fn turn_about(points: &[Point3], dir: Vec3) -> f64 {
    let Some(&first) = points.first() else {
        return 0.0;
    };
    points
        .windows(2)
        .map(|w| match w {
            [a, b] => (*a - first).cross(*b - first).dot(dir),
            _ => 0.0,
        })
        .sum::<f64>()
        * 0.5
}

/// An edge of [`loop_turn`]'s view: its ends and its length.
type Edge = ([f64; 2], [f64; 2], f64);

/// Which way a closed polyline `points` (its last point on its first) turns about `dir`, seen
/// along it: [`Sense::Forward`] counter-clockwise (the curve's left as the sweep sees it is
/// inside), [`Sense::Reversed`] clockwise. `None` where that cannot be told: the view crosses
/// itself (its lobes turn opposite ways) or touches itself within a billionth of its size, it
/// encloses no area (within a billionth of its size squared), it has fewer than 4 or more than
/// [`MAX_LOOP_POINTS`] points, or its numbers are not finite.
///
/// Two edges cross when each one's ends lie on the two sides of the other's line, past a
/// band. The pin's band is a billionth of the size squared in the cross product for every
/// edge, so a crossing nearly along a short edge is unseen
/// (`bug:self-crossing-loop-given-a-turn`; `a_short_edge_crossed_nearly_along_it_is_seen`). Here the
/// band is the smaller of the pin's and the touch distance times the edge's length: every
/// crossing the pin sees is seen, and that one too (88 `PF25 as built`).
#[must_use]
pub fn loop_turn(points: &[Point3], dir: Vec3) -> Option<Sense> {
    let k = dir.normalized()?.as_vec();
    if points.len() < 4 || points.len() > MAX_LOOP_POINTS {
        return None;
    }
    // Two axes square to the sweep: the view along it.
    let pick = if k.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let (_, u) = (pick - k * pick.dot(k)).length_and_unit()?;
    let u = u.as_vec();
    let v = k.cross(u);
    let first = *points.first()?;
    let flat: Vec<[f64; 2]> = points
        .iter()
        .map(|p| [(*p - first).dot(u), (*p - first).dot(v)])
        .collect();
    if flat.iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    let size = flat
        .iter()
        .fold(0.0_f64, |m, [x, y]| m.max(x.abs()).max(y.abs()));
    let area = turn_about(points, k);
    if !(area.is_finite() && area.abs() > 1e-9 * size * size) {
        return None;
    }
    let tol = 1e-9 * size;
    let side = |a: [f64; 2], b: [f64; 2], p: [f64; 2]| {
        (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
    };
    // Each end of the other edge more than `tol` from the edge's line, on its two sides.
    let apart = |(a, b, l): Edge, c: [f64; 2], d: [f64; 2]| {
        let (s, t) = (side(a, b, c), side(a, b, d));
        let eps = tol * l.min(size);
        (s > eps && t < -eps) || (s < -eps && t > eps)
    };
    // `p` within `tol` of the edge: of its line, and between its ends.
    let on = |(a, b, l): Edge, p: [f64; 2]| {
        let (ex, ey) = (b[0] - a[0], b[1] - a[1]);
        let t = (p[0] - a[0]) * ex + (p[1] - a[1]) * ey;
        side(a, b, p).abs() <= tol * l && t >= -tol * l && t <= l * l + tol * l
    };
    // A point repeated within `tol` is taken once, so the edge of no length it would make does
    // not make its neighbours' shared end a touch.
    let near = |p: [f64; 2], q: [f64; 2]| {
        let (dx, dy) = (p[0] - q[0], p[1] - q[1]);
        dx * dx + dy * dy <= tol * tol
    };
    let mut kept: Vec<[f64; 2]> = Vec::with_capacity(flat.len());
    for p in &flat {
        match kept.last() {
            Some(q) if near(*p, *q) => {}
            _ => kept.push(*p),
        }
    }
    let edges: Vec<Edge> = kept
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some((*a, *b, fmath::hypot(b[0] - a[0], b[1] - a[1]))),
            _ => None,
        })
        .collect();
    let last = edges.len().saturating_sub(1);
    // Neighbours share an end and the first edge meets the last: those pairs are skipped.
    for (i, &e @ (a, b, _)) in edges.iter().enumerate() {
        for (j, &f @ (c, d, _)) in edges.iter().enumerate().skip(i + 2) {
            if i == 0 && j == last {
                continue;
            }
            let through = apart(e, c, d) && apart(f, a, b);
            let touch = on(e, c) || on(e, d) || on(f, a) || on(f, b);
            if through || touch {
                return None;
            }
        }
    }
    Some(if area > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    })
}

#[cfg(test)]
#[path = "curve_sweep_tests.rs"]
mod tests;
