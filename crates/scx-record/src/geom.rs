// Written for solidcorex. Apache-2.0.
//! The geometry records (research 63 RE2): every curve and surface kind a body holds, written
//! once through [`Sink`] and read once through [`Source`], so binary and text share one
//! field order.
//!
//! A record stores what the type's constructor takes and nothing derived: a frame's origin,
//! x and z (its y is `z × x`), a kind's sizes and [`Sense`], a cone's half-angle (its slope
//! is computed), a NURBS curve's degree, knots, points and weights (the point count is the
//! knot count less the degree less one). Nothing is built unchecked: each read value goes
//! back through the type's own checked constructor, and a value that constructor refuses is
//! its cause, framed ([`ReadCause::Frame`], [`ReadCause::Curve`], [`ReadCause::Surface`]).
//!
//! Every record is canonical: `encode(decode(x)) == x` for every `x` that decodes, and
//! `decode(encode(v)) == v` to the bit for every value the constructors and edits build, but
//! for the certified bounds of a blend face's net beside a rail joint: they are proved on
//! reading, not stored, and may grow once, on the first read (`crate::blend`).
//! Two places need care for that:
//!
//! - A frame's axes are read back as they are ([`Frame::from_axes`]), not normalized again
//!   ([`Frame::new`] rounds them a second time and moves an ulp in most frames).
//! - A rational NURBS value keeps both its points `P` and its homogeneous points `w P`; which
//!   one its constructor computed from the other depends on how it was built
//!   ([`NurbsCurve::new`] computes `w P`, [`NurbsCurve::from_homogeneous`] computes `P`). The
//!   record stores the pair the value was built from, as a [`Form`]: the points when every
//!   `w P` is its point times its weight, rounded; else the homogeneous points when every
//!   `P` is its `w P` over its weight, rounded. A homogeneous record whose points would
//!   also pass the first test is refused ([`ReadCause::NonCanonical`]), so each value has
//!   one spelling; a value that passes neither is not written
//!   ([`WriteCause::MixedRational`]). No constructor builds one, but an edit that maps `P` and
//!   `w P` each as stored can ([`NurbsCurve::scaled`] by a factor that is no power of two,
//!   [`NurbsCurve::moved`]), as can one that writes some points anew
//!   ([`NurbsSurface::with_points`]). Whoever puts such a value in a body gives it its quotients
//!   back first, the homogeneous points kept, so the curve is the same: `scx_brep`'s transform
//!   does for the trims it scales.

use std::borrow::Cow;
use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_curve::{
    AngleAxis, AngleLine2, AngleWave2, BoostLine2, Boosts, Chart, ChartKind, Circle, Circle2,
    Curve, Curve2, CurveError, Ellipse, Ellipse2, Hyperbola, Hyperbola2, Line, Line2, OnChart,
    Parabola, Parabola2, ParamShift,
};
use scx_num::Length;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{
    CanalError, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, SideOrigin, SpineMap,
};
use scx_surface::blend::HoldSection;
use scx_surface::{
    Cone, Cylinder, Definition, Motion, Plane, ProceduralError, Sphere, Surface, SurfaceError,
    Torus,
};

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::tag::Tag;
use crate::tags;
use crate::wire::{Sink, Source};

/// A value that writes itself to a [`Sink`] and reads itself back from a [`Source`], to the
/// bit. A record nested in a larger one: no magic, no version (the enclosing record's
/// header carries them).
pub trait Record: Sized {
    /// Write the value.
    ///
    /// # Errors
    ///
    /// The sink's [`WriteError`] (a non-finite number, a list over `u32::MAX`), or one of
    /// this module's: [`WriteCause::MixedRational`], [`WriteCause::NoRecord`].
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError>;

    /// Read a value, rebuilt through its type's checked constructor.
    ///
    /// # Errors
    ///
    /// The source's [`ReadError`], or the constructor's cause framed as
    /// [`ReadCause::Frame`], [`ReadCause::Curve`] or [`ReadCause::Surface`], or
    /// [`ReadCause::NonCanonical`].
    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError>;
}

tags! {
    /// A [`Curve`]'s kind.
    pub(crate) enum CurveKind: "curve" {
        Line = 0, "line";
        Circle = 1, "circle";
        Ellipse = 2, "ellipse";
        Parabola = 3, "parabola";
        Hyperbola = 4, "hyperbola";
        Nurbs = 5, "nurbs";
    }
}

tags! {
    /// A [`Curve2`]'s kind: [`CurveKind`]'s codes and words, and the two angle curves.
    pub(crate) enum Curve2Kind: "curve2" {
        Line = 0, "line";
        Circle = 1, "circle";
        Ellipse = 2, "ellipse";
        Parabola = 3, "parabola";
        Hyperbola = 4, "hyperbola";
        Nurbs = 5, "nurbs";
        AngleLine = 6, "angle_line";
        AngleWave = 7, "angle_wave";
        OnChart = 8, "on_chart";
        OnChartShifted = 9, "on_chart_shifted";
        BoostLine = 10, "boost_line";
    }
}

tags! {
    /// A [`Chart`]'s kind.
    pub(crate) enum ChartTag: "chart" {
        Plane = 0, "plane";
        Cylinder = 1, "cylinder";
        Cone = 2, "cone";
        Sphere = 3, "sphere";
        Torus = 4, "torus";
    }
}

tags! {
    /// A [`Surface`]'s kind.
    pub(crate) enum SurfaceKind: "surface" {
        Plane = 0, "plane";
        Cylinder = 1, "cylinder";
        Cone = 2, "cone";
        Sphere = 3, "sphere";
        Torus = 4, "torus";
        Nurbs = 5, "nurbs";
        Blend = 6, "blend";
        Sweep = 7, "sweep";
        BlendNet = 8, "blend_net";
        Offset = 9, "offset";
        Revolution = 10, "revolution";
        BlendAcross = 11, "blend_across";
        DraftWall = 12, "draft_wall";
        Extrusion = 13, "extrusion";
        BlendRevolved = 14, "blend_revolved";
        BlendCoarse = 15, "blend_coarse";
        BlendSpined = 16, "blend_spined";
        BlendHoldLine = 17, "blend_hold_line";
        BlendHoldEnvelope = 18, "blend_hold_envelope";
    }
}

tags! {
    /// [`Sense`] on the wire.
    pub(crate) enum SenseTag: "sense" {
        Forward = 0, "forward";
        Reversed = 1, "reversed";
    }
}

tags! {
    /// [`AngleAxis`] on the wire.
    pub(crate) enum AxisTag: "angle_axis" {
        U = 0, "u";
        V = 1, "v";
    }
}

tags! {
    /// An [`Arcs`]'s sweep: a turn (its period follows), the half turn, or a single arc of
    /// any extent (its map's centre and scale follow).
    pub(crate) enum SweepTag: "sweep" {
        Turn = 0, "turn";
        Half = 1, "half";
        Mobius = 2, "mobius";
    }
}

tags! {
    /// Which control data a NURBS record stores; see the [module](self) docs.
    pub(crate) enum Form: "nurbs_form" {
        /// No weights: the points.
        Polynomial = 0, "polynomial";
        /// The points, then the weights; read through `new`, which computes `w P`.
        Points = 1, "points";
        /// The homogeneous points `w P`, then the weights; read through
        /// `from_homogeneous`, which computes `P`.
        Homogeneous = 2, "homogeneous";
    }
}

// ---- small parts -------------------------------------------------------------------------

pub(crate) fn put_all<S: Sink>(w: &mut S, xs: &[f64]) -> Result<(), WriteError> {
    for &x in xs {
        w.f64(x)?;
    }
    Ok(())
}

pub(crate) fn take_n<const N: usize, R: Source>(r: &mut R) -> Result<[f64; N], ReadError> {
    let mut out = [0.0; N];
    for x in &mut out {
        *x = r.f64()?;
    }
    Ok(out)
}

/// A point's three numbers, `x` first.
pub(crate) fn put_point<S: Sink>(w: &mut S, p: Point3) -> Result<(), WriteError> {
    put_all(w, &[p.x, p.y, p.z])
}

pub(crate) fn take_point<R: Source>(r: &mut R) -> Result<Point3, ReadError> {
    let [x, y, z] = take_n::<3, R>(r)?;
    Ok(Point3::new(x, y, z))
}

/// A vector's three numbers, `x` first.
pub(crate) fn put_vec<S: Sink>(w: &mut S, v: Vec3) -> Result<(), WriteError> {
    put_all(w, &[v.x, v.y, v.z])
}

pub(crate) fn take_vec<R: Source>(r: &mut R) -> Result<Vec3, ReadError> {
    let [x, y, z] = take_n::<3, R>(r)?;
    Ok(Vec3::new(x, y, z))
}

pub(crate) fn put_sense<S: Sink>(w: &mut S, sense: Sense) {
    w.tag(match sense {
        Sense::Forward => SenseTag::Forward,
        Sense::Reversed => SenseTag::Reversed,
    });
}

pub(crate) fn take_sense<R: Source>(r: &mut R) -> Result<Sense, ReadError> {
    Ok(match r.tag()? {
        SenseTag::Forward => Sense::Forward,
        SenseTag::Reversed => Sense::Reversed,
    })
}

fn put_length<S: Sink>(w: &mut S, l: Length) -> Result<(), WriteError> {
    w.f64(l.mm())
}

fn take_length<R: Source>(r: &mut R) -> Result<Length, ReadError> {
    Ok(Length::from_mm(r.f64()?))
}

/// The error of a curve record that started at `at`.
fn curve_at(at: usize) -> impl FnOnce(CurveError) -> ReadError {
    move |e| ReadError::new(at, ReadCause::Curve(Box::new(e)))
}

/// The error of a surface record that started at `at`.
pub(crate) fn surface_at(at: usize) -> impl FnOnce(SurfaceError) -> ReadError {
    move |e| ReadError::new(at, ReadCause::Surface(Box::new(e)))
}

/// The error of a procedural face's record that started at `at`.
pub(crate) fn face_refused(at: usize) -> impl Fn(ProceduralError) -> ReadError + Copy {
    move |e| surface_at(at)(SurfaceError::Procedural(e))
}

/// The range of a procedural face's record that started at `at`; one that is not in order is
/// [`ProceduralError::Range`].
pub(crate) fn face_range(min: f64, max: f64, at: usize) -> Result<Extent1d, ReadError> {
    Extent1d::new(min, max).ok_or_else(|| face_refused(at)(ProceduralError::Range { min, max }))
}

/// The error at `at` for a spelling the writer of `record` never makes.
pub(crate) fn not_canonical(at: usize, record: &'static str) -> ReadError {
    ReadError::new(at, ReadCause::NonCanonical { record })
}

/// `v` as the unit vector a `record` holds, kept to the bit ([`UnitVec3::checked`]). One a
/// constructor would normalize again would write back as another record, so it is refused
/// ([`not_canonical`]).
pub(crate) fn unit_vec(v: Vec3, at: usize, record: &'static str) -> Result<UnitVec3, ReadError> {
    UnitVec3::checked(v).ok_or_else(|| not_canonical(at, record))
}

/// The error for a value this crate has no record for: a variant added to a
/// `#[non_exhaustive]` enum after this crate, or a face its definition does not build again.
pub(crate) fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), WriteCause::NoRecord { record })
}

/// Origin, x, z: nine numbers, read back through [`Frame::from_axes`].
impl Record for Frame {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        let (o, x, z) = (self.origin(), *self.x(), *self.z());
        put_all(w, &[o.x, o.y, o.z, x.x, x.y, x.z, z.x, z.y, z.z])
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let at = r.at();
        let [ox, oy, oz, xx, xy, xz, zx, zy, zz] = take_n::<9, _>(r)?;
        Self::from_axes(
            Point3::new(ox, oy, oz),
            Vec3::new(xx, xy, xz),
            Vec3::new(zx, zy, zz),
        )
        .map_err(|e| ReadError::new(at, ReadCause::Frame(e)))
    }
}

/// Origin, x: four numbers, read back through [`Frame2::from_axis`].
impl Record for Frame2 {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        let (o, x) = (self.origin(), *self.x());
        put_all(w, &[o.x, o.y, x.x, x.y])
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let at = r.at();
        let [ox, oy, xx, xy] = take_n::<4, _>(r)?;
        Self::from_axis(Point2::new(ox, oy), Vec2::new(xx, xy))
            .map_err(|e| ReadError::new(at, ReadCause::Frame(e)))
    }
}

fn put_arcs<S: Sink>(w: &mut S, arcs: Arcs) -> Result<(), WriteError> {
    if let Some(span) = arcs.mobius_span() {
        w.tag(SweepTag::Mobius);
        w.f64(span)
    } else if arcs.is_turn() {
        w.tag(SweepTag::Turn);
        w.f64(arcs.length())
    } else {
        w.tag(SweepTag::Half);
        Ok(())
    }
}

fn take_arcs<R: Source>(r: &mut R) -> Result<Arcs, ReadError> {
    match r.tag()? {
        SweepTag::Turn => {
            let at = r.at();
            Arcs::try_turn(r.f64()?).map_err(curve_at(at))
        }
        SweepTag::Half => Ok(Arcs::half()),
        SweepTag::Mobius => {
            let at = r.at();
            Arcs::mobius(r.f64()?).map_err(curve_at(at))
        }
    }
}

fn put_axis<S: Sink>(w: &mut S, axis: AngleAxis) {
    w.tag(match axis {
        AngleAxis::U => AxisTag::U,
        AngleAxis::V => AxisTag::V,
    });
}

fn take_axis<R: Source>(r: &mut R) -> Result<AngleAxis, ReadError> {
    Ok(match r.tag()? {
        AxisTag::U => AngleAxis::U,
        AxisTag::V => AngleAxis::V,
    })
}

// ---- NURBS -------------------------------------------------------------------------------

/// Whether each `wp[i]` is `p[i]` times `w[i]`, rounded, to the bit: what `new` computes.
fn products<const D: usize>(p: &[[f64; D]], w: &[f64], wp: &[[f64; D]]) -> bool {
    p.iter().zip(w).zip(wp).all(|((p, &w), wp)| {
        p.iter()
            .zip(wp)
            .all(|(&x, &h)| (x * w).to_bits() == h.to_bits())
    })
}

/// Whether each `p[i]` is `wp[i]` over `w[i]`, rounded, to the bit: what
/// `from_homogeneous` computes.
fn quotients<const D: usize>(p: &[[f64; D]], w: &[f64], wp: &[[f64; D]]) -> bool {
    p.iter().zip(w).zip(wp).all(|((p, &w), wp)| {
        p.iter()
            .zip(wp)
            .all(|(&x, &h)| (h / w).to_bits() == x.to_bits())
    })
}

/// The form a rational value with points `p`, weights `w` and homogeneous points `wp` is
/// written in, or `None` when neither rebuilds it.
fn rational_form<const D: usize>(p: &[[f64; D]], w: &[f64], wp: &[[f64; D]]) -> Option<Form> {
    if products(p, w, wp) {
        Some(Form::Points)
    } else if quotients(p, w, wp) {
        Some(Form::Homogeneous)
    } else {
        None
    }
}

/// The control points of `n` as [`rational_form`] reads them: where they are not all what the
/// homogeneous points are products of, those of a side stated to be a point ([`SideOrigin::Point`]) are the
/// quotients, as [`NurbsSurface::with_stated_sides`] gives the point back.
fn as_quotients<'n>(
    n: &'n NurbsSurface<3>,
    rational: Option<(&[f64], &[[f64; 3]])>,
) -> Cow<'n, [[f64; 3]]> {
    let points = n.points();
    let all = Cow::Borrowed(points.points());
    let Some((weights, weighted)) = rational else {
        return all;
    };
    let on = n.side_origins().map(|s| s.point().is_some());
    if on == [false; 4] || products(&all, weights, weighted) {
        return all;
    }
    let (rows, cols) = (points.nrows(), points.ncols());
    let mut out = all.into_owned();
    for (k, ((p, &w), h)) in out.iter_mut().zip(weights).zip(weighted).enumerate() {
        let (i, j) = (k.checked_div(cols), k.checked_rem(cols));
        let ends = [
            i == Some(0),
            i == rows.checked_sub(1),
            j == Some(0),
            j == cols.checked_sub(1),
        ];
        if ends.into_iter().zip(on).any(|(end, on)| end && on) {
            *p = h.map(|x| x / w);
        }
    }
    Cow::Owned(out)
}

/// The form, then the points or homogeneous points, then the weights of a rational value.
fn put_control<S: Sink, const D: usize>(
    w: &mut S,
    points: &[[f64; D]],
    rational: Option<(&[f64], &[[f64; D]])>,
) -> Result<(), WriteError> {
    w.line();
    let Some((weights, weighted)) = rational else {
        w.tag(Form::Polynomial);
        return put_points(w, points);
    };
    let form = rational_form(points, weights, weighted)
        .ok_or_else(|| WriteError::new(w.at(), WriteCause::MixedRational { record: "nurbs" }))?;
    w.tag(form);
    put_points(
        w,
        if form == Form::Points {
            points
        } else {
            weighted
        },
    )?;
    w.line();
    put_all(w, weights)
}

fn put_points<S: Sink, const D: usize>(w: &mut S, points: &[[f64; D]]) -> Result<(), WriteError> {
    w.line();
    for p in points {
        put_all(w, p)?;
    }
    Ok(())
}

/// `n` points, grown as they are read: a corrupt count costs no more than the input holds.
fn take_points<R: Source, const D: usize>(r: &mut R, n: usize) -> Result<Vec<[f64; D]>, ReadError> {
    r.line();
    let mut out = Vec::with_capacity(n.min(crate::wire::ROOM));
    for _ in 0..n {
        out.push(take_n::<D, _>(r)?);
    }
    Ok(out)
}

fn take_weights<R: Source>(r: &mut R, n: usize) -> Result<Vec<f64>, ReadError> {
    r.line();
    let mut out = Vec::with_capacity(n.min(crate::wire::ROOM));
    for _ in 0..n {
        out.push(r.f64()?);
    }
    Ok(out)
}

fn put_knots<S: Sink>(w: &mut S, knots: &KnotVector) -> Result<(), WriteError> {
    let degree = u32::try_from(knots.degree()).map_err(|_| {
        WriteError::new(
            w.at(),
            WriteCause::TooLong {
                len: knots.degree(),
            },
        )
    })?;
    w.u32(degree);
    w.line();
    w.list(knots.knots(), |w, &k| w.f64(k))
}

/// The degree and the knots, unchecked: the caller builds the [`KnotVector`] and frames
/// its error.
fn take_knots<R: Source>(r: &mut R) -> Result<(usize, Vec<f64>), ReadError> {
    let degree = r.u32()? as usize;
    r.line();
    let knots = r.list(Source::f64)?;
    Ok((degree, knots))
}

/// Degree, knots, form, then the points or homogeneous points and the weights.
impl<const D: usize> Record for NurbsCurve<D> {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        put_knots(w, self.knot_vector())?;
        put_control(w, self.points(), self.weights().zip(self.weighted_points()))
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let at = r.at();
        let (degree, knots) = take_knots(r)?;
        let knots = KnotVector::new(degree, knots)
            .map_err(|e| ReadError::new(at, ReadCause::Curve(Box::new(CurveError::Nurbs(e)))))?;
        let n = knots.point_count();
        r.line();
        let form: Form = r.tag()?;
        let data = take_points::<R, D>(r, n)?;
        let nurbs = |e| CurveError::Nurbs(e);
        match form {
            Form::Polynomial => Self::new(knots, data, None).map_err(|e| curve_at(at)(nurbs(e))),
            Form::Points => {
                let weights = take_weights(r, n)?;
                Self::new(knots, data, Some(weights)).map_err(|e| curve_at(at)(nurbs(e)))
            }
            Form::Homogeneous => {
                let weights = take_weights(r, n)?;
                let c = Self::from_homogeneous(knots, data, weights)
                    .map_err(|e| curve_at(at)(nurbs(e)))?;
                match (c.weights(), c.weighted_points()) {
                    (Some(w), Some(wp)) if !products(c.points(), w, wp) => Ok(c),
                    _ => Err(ReadError::new(
                        at,
                        ReadCause::NonCanonical { record: "nurbs" },
                    )),
                }
            }
        }
    }
}

tags! {
    /// What stands before a net's control data: its [`Form`] alone (the same codes and words),
    /// or the directions it repeats in ([`NurbsSurface::period`]) and then the form. The period
    /// itself is the domain's length, so only the directions are stored.
    enum NetHead: "nurbs_form" {
        Polynomial = 0, "polynomial";
        Points = 1, "points";
        Homogeneous = 2, "homogeneous";
        PeriodicU = 3, "periodic_u";
        PeriodicV = 4, "periodic_v";
        PeriodicUv = 5, "periodic_uv";
        Canal = 6, "canal";
        PolePoints = 7, "pole_points";
    }
}

tags! {
    /// What a net states of one of its sides beside its numbers ([`SideOrigin`], format 36, row
    /// PF7215).
    enum SideStated: "nurbs_side" {
        /// Nothing.
        Unstated = 0, "unstated";
        /// The side is the point that follows.
        Point = 1, "point";
        /// The side is a point to rounding in a net first saved before format 36.
        Older = 2, "older";
    }
}

/// The first format version that states which sides of a net are points.
const POLE_POINTS_SINCE: u16 = 36;

/// The u degree and knots, the v degree and knots, the canal it was proved on if any (the
/// `canal` head, then the spine, the map's `a`, `b` and `along_v`, and the radius: format
/// 19, row PF4452), what is known of its sides if anything (the `pole_points` head, then for each of
/// `u` min, `u` max, `v` min, `v` max a [`SideStated`] and a point's coordinates: format 36, row PF7215), the
/// directions it repeats in if any, the form, then the net row by row
/// (u index major) and its weights. A canal is never taken on the record's word: it is
/// proved again on read ([`NurbsSurface::with_proved_canal`]), its bound with it, and a
/// canal the proof refuses is dropped, the net kept.
///
/// That a side is a point is the writer's word and part of the geometry: a very short edge can have the
/// same numbers. What the numbers contradict is dropped, the net kept as it stands
/// ([`NurbsSurface::with_stated_points`]). A net of a record before format 36 states nothing: its
/// sides that are points to rounding are marked so ([`NurbsSurface::with_older_sides`]) and written so
/// again, never as a point. A net of format 36 that states nothing is not guessed at.
impl Record for NurbsSurface<3> {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        put_knots(w, self.knot_vector(ParamAxis::U))?;
        w.line();
        put_knots(w, self.knot_vector(ParamAxis::V))?;
        if let Some(c) = self.canal() {
            w.line();
            w.tag(NetHead::Canal);
            c.spine().put(w)?;
            let map = c.map();
            w.f64(map.a)?;
            w.f64(map.b)?;
            w.bool(map.along_v);
            w.f64(c.radius())?;
        }
        let rational = self
            .weights()
            .zip(self.weighted_points())
            .map(|(w, wp)| (w.points(), wp.points()));
        if *self.side_origins() != [SideOrigin::Unstated; 4] {
            w.line();
            w.tag(NetHead::PolePoints);
            for side in self.side_origins() {
                match side {
                    SideOrigin::Unstated => w.tag(SideStated::Unstated),
                    SideOrigin::Point(p) => {
                        w.tag(SideStated::Point);
                        put_all(w, p)?;
                    }
                    SideOrigin::Older => w.tag(SideStated::Older),
                }
            }
        }
        let periodic = [ParamAxis::U, ParamAxis::V].map(|a| self.period(a).is_some());
        if let Some(head) = match periodic {
            [false, false] => None,
            [true, false] => Some(NetHead::PeriodicU),
            [false, true] => Some(NetHead::PeriodicV),
            [true, true] => Some(NetHead::PeriodicUv),
        } {
            w.line();
            w.tag(head);
        }
        let points = as_quotients(self, rational);
        put_control(w, &points, rational)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let at = r.at();
        let fail = |e: NurbsSurfaceError| {
            ReadError::new(at, ReadCause::Surface(Box::new(SurfaceError::Nurbs(e))))
        };
        let axis_knots = |r: &mut R, axis| {
            let (degree, knots) = take_knots(r)?;
            KnotVector::new(degree, knots)
                .map_err(|cause| fail(NurbsSurfaceError::BadKnots { axis, cause }))
        };
        let u = axis_knots(r, ParamAxis::U)?;
        r.line();
        let v = axis_knots(r, ParamAxis::V)?;
        let (rows, cols) = (u.point_count(), v.point_count());
        // Each count is below the input's length, so the product does not overflow a
        // 64-bit `usize`; on a narrower one an overflow is more than the input holds.
        let n = rows
            .checked_mul(cols)
            .ok_or_else(|| ReadError::new(r.at(), ReadCause::Truncated))?;
        r.line();
        let mut head = r.tag()?;
        let canal = if head == NetHead::Canal {
            let spine = NurbsCurve::<3>::take(r)?;
            let (a, b) = (r.f64()?, r.f64()?);
            let along_v = r.bool()?;
            let radius = r.f64()?;
            r.line();
            head = r.tag()?;
            Some((spine, SpineMap { a, b, along_v }, radius))
        } else {
            None
        };
        let mut stated = [SideOrigin::Unstated; 4];
        if head == NetHead::PolePoints {
            for side in &mut stated {
                *side = match r.tag()? {
                    SideStated::Unstated => SideOrigin::Unstated,
                    SideStated::Point => SideOrigin::Point(take_n::<3, _>(r)?),
                    SideStated::Older => SideOrigin::Older,
                };
            }
            if stated == [SideOrigin::Unstated; 4] {
                return Err(ReadError::new(
                    at,
                    ReadCause::NonCanonical { record: "nurbs" },
                ));
            }
            r.line();
            head = r.tag()?;
        }
        let (periodic, form) = match head {
            NetHead::Canal | NetHead::PolePoints => {
                return Err(ReadError::new(
                    at,
                    ReadCause::NonCanonical { record: "nurbs" },
                ));
            }
            NetHead::Polynomial => ([false, false], Form::Polynomial),
            NetHead::Points => ([false, false], Form::Points),
            NetHead::Homogeneous => ([false, false], Form::Homogeneous),
            head @ (NetHead::PeriodicU | NetHead::PeriodicV | NetHead::PeriodicUv) => {
                r.line();
                let (u, v) = (head != NetHead::PeriodicV, head != NetHead::PeriodicU);
                ([u, v], r.tag()?)
            }
        };
        let data = Net::new(rows, cols, take_points::<R, 3>(r, n)?).map_err(fail)?;
        let weights = match form {
            Form::Polynomial => None,
            Form::Points | Form::Homogeneous => {
                Some(Net::new(rows, cols, take_weights(r, n)?).map_err(fail)?)
            }
        };
        let net = match (form, weights) {
            (Form::Homogeneous, Some(weights)) => {
                let s = Self::from_homogeneous(u, v, data, weights).map_err(fail)?;
                match (s.weights(), s.weighted_points()) {
                    (Some(w), Some(wp))
                        if !products(s.points().points(), w.points(), wp.points()) =>
                    {
                        s
                    }
                    _ => {
                        return Err(ReadError::new(
                            at,
                            ReadCause::NonCanonical { record: "nurbs" },
                        ));
                    }
                }
            }
            (_, weights) => Self::new(u, v, data, weights).map_err(fail)?,
        };
        // A period is never taken on the record's word: the ends are shown to meet.
        let net = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .zip(periodic)
            .filter(|&(_, p)| p)
            .try_fold(net, |net, (axis, _)| net.with_stated_period(axis))
            .map_err(fail)?;
        let net = if r.version().is_some_and(|v| v < POLE_POINTS_SINCE) {
            net.with_older_sides()
        } else {
            net.with_stated_sides(stated)
        };
        // Nor a canal: the net is proved on it again. A canal the net is not proved on is
        // dropped and the net kept, as an import keeps a net its proof refuses: the record's
        // net is read whole, only its claim is not taken (unreadable bytes are refused above). A
        // proof the reader's budget or stop ended says nothing of the net: the read ends with it.
        let Some((spine, map, radius)) = canal else {
            return Ok(net);
        };
        let (budget, stop) = r.work();
        // (the proof takes a copy, so that the net is there where it is refused)
        stop.check()
            .map_err(NurbsSurfaceError::Stopped)
            .map_err(fail)?;
        budget
            .charge(net.points().points().len() as u64)
            .map_err(NurbsSurfaceError::Exhausted)
            .map_err(fail)?;
        let proved = (net.clone()).with_proved_canal_within(spine, map, radius, budget, stop);
        match proved {
            Err(CanalError::Surface(
                e @ (NurbsSurfaceError::Exhausted(_) | NurbsSurfaceError::Stopped(_)),
            )) => Err(fail(e)),
            proved => Ok(proved.unwrap_or(net)),
        }
    }
}

// ---- curves ------------------------------------------------------------------------------

/// The kind's tag, then its fields: a line's origin and direction; a conic's frame, sizes
/// and sense; a NURBS curve's record.
impl Record for Curve {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match self {
            Self::Line(l) => {
                w.tag(CurveKind::Line);
                let (o, d) = (l.origin(), l.direction());
                put_all(w, &[o.x, o.y, o.z, d.x, d.y, d.z])
            }
            Self::Circle(c) => {
                w.tag(CurveKind::Circle);
                c.frame().put(w)?;
                put_length(w, c.radius())?;
                put_sense(w, c.sense());
                Ok(())
            }
            Self::Ellipse(e) => {
                w.tag(CurveKind::Ellipse);
                e.frame().put(w)?;
                put_length(w, e.semi_x())?;
                put_length(w, e.semi_y())?;
                put_sense(w, e.sense());
                Ok(())
            }
            Self::Parabola(p) => {
                w.tag(CurveKind::Parabola);
                p.frame().put(w)?;
                put_length(w, p.focal())?;
                put_sense(w, p.sense());
                Ok(())
            }
            Self::Hyperbola(h) => {
                w.tag(CurveKind::Hyperbola);
                h.frame().put(w)?;
                put_length(w, h.semi_x())?;
                put_length(w, h.semi_y())?;
                put_sense(w, h.sense());
                Ok(())
            }
            Self::Nurbs(n) => {
                w.tag(CurveKind::Nurbs);
                w.line();
                n.put(w)
            }
            _ => Err(no_record(w, CurveKind::RECORD)),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let kind: CurveKind = r.tag()?;
        let at = r.at();
        match kind {
            CurveKind::Line => {
                let [ox, oy, oz, dx, dy, dz] = take_n::<6, _>(r)?;
                Line::new(Point3::new(ox, oy, oz), Vec3::new(dx, dy, dz))
                    .map(Self::Line)
                    .map_err(curve_at(at))
            }
            CurveKind::Circle => {
                let frame = Frame::take(r)?;
                let radius = take_length(r)?;
                let sense = take_sense(r)?;
                Circle::new(frame, radius, sense)
                    .map(Self::Circle)
                    .map_err(curve_at(at))
            }
            CurveKind::Ellipse => {
                let frame = Frame::take(r)?;
                let (a, b) = (take_length(r)?, take_length(r)?);
                let sense = take_sense(r)?;
                Ellipse::new(frame, a, b, sense)
                    .map(Self::Ellipse)
                    .map_err(curve_at(at))
            }
            CurveKind::Parabola => {
                let frame = Frame::take(r)?;
                let focal = take_length(r)?;
                let sense = take_sense(r)?;
                Parabola::new(frame, focal, sense)
                    .map(Self::Parabola)
                    .map_err(curve_at(at))
            }
            CurveKind::Hyperbola => {
                let frame = Frame::take(r)?;
                let (a, b) = (take_length(r)?, take_length(r)?);
                let sense = take_sense(r)?;
                Hyperbola::new(frame, a, b, sense)
                    .map(Self::Hyperbola)
                    .map_err(curve_at(at))
            }
            CurveKind::Nurbs => {
                r.line();
                Ok(Self::Nurbs(Arc::new(NurbsCurve::take(r)?)))
            }
        }
    }
}

/// As [`Curve`] in the plane, and the angle curves: the arcs, then the fields in their
/// constructor's order.
impl Record for Curve2 {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match self {
            Self::Line(l) => {
                w.tag(Curve2Kind::Line);
                let (o, d) = (l.origin(), l.direction());
                put_all(w, &[o.x, o.y, d.x, d.y])
            }
            Self::Circle(c) => {
                w.tag(Curve2Kind::Circle);
                c.frame().put(w)?;
                put_length(w, c.radius())?;
                put_sense(w, c.sense());
                Ok(())
            }
            Self::Ellipse(e) => {
                w.tag(Curve2Kind::Ellipse);
                e.frame().put(w)?;
                put_length(w, e.semi_x())?;
                put_length(w, e.semi_y())?;
                put_sense(w, e.sense());
                Ok(())
            }
            Self::Parabola(p) => {
                w.tag(Curve2Kind::Parabola);
                p.frame().put(w)?;
                put_length(w, p.focal())?;
                put_sense(w, p.sense());
                Ok(())
            }
            Self::Hyperbola(h) => {
                w.tag(Curve2Kind::Hyperbola);
                h.frame().put(w)?;
                put_length(w, h.semi_x())?;
                put_length(w, h.semi_y())?;
                put_sense(w, h.sense());
                Ok(())
            }
            Self::Nurbs(n) => {
                w.tag(Curve2Kind::Nurbs);
                w.line();
                n.put(w)
            }
            Self::AngleLine(a) => {
                w.tag(Curve2Kind::AngleLine);
                put_arcs(w, a.arcs())?;
                put_axis(w, a.axis());
                w.f64(a.start())?;
                put_sense(w, a.sense());
                put_all(w, &[a.other(), a.rate()])?;
                // A single arc's map is relative to its middle's parameter.
                if a.arcs().is_mobius() {
                    w.f64(a.offset())?;
                }
                Ok(())
            }
            Self::AngleWave(a) => {
                w.tag(Curve2Kind::AngleWave);
                put_arcs(w, a.arcs())?;
                w.f64(a.start())?;
                put_sense(w, a.sense());
                let (c, s) = a.amplitudes();
                put_all(w, &[a.mean(), c, s])
            }
            Self::BoostLine(a) => {
                w.tag(Curve2Kind::BoostLine);
                let b = a.boosts();
                put_all(w, &[b.start(), b.end()])?;
                w.u32(b.pieces());
                put_axis(w, a.axis());
                w.f64(a.start())?;
                put_sense(w, a.sense());
                put_all(w, &[a.other(), a.rate()])
            }
            Self::OnChart(o) => {
                let shift = o.shift();
                let shifted = shift != ParamShift::NONE;
                w.tag(if shifted {
                    Curve2Kind::OnChartShifted
                } else {
                    Curve2Kind::OnChart
                });
                w.line();
                o.curve().put(w)?;
                o.chart().put(w)?;
                let [a, b] = o.reference();
                put_all(w, &[o.over().min(), o.over().max(), a.x, a.y, b.x, b.y])?;
                if shifted {
                    put_all(w, &[shift.by(), shift.stretch()])?;
                }
                Ok(())
            }
            _ => Err(no_record(w, Curve2Kind::RECORD)),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let kind: Curve2Kind = r.tag()?;
        let at = r.at();
        match kind {
            Curve2Kind::Line => {
                let [ox, oy, dx, dy] = take_n::<4, _>(r)?;
                Line2::new(Point2::new(ox, oy), Vec2::new(dx, dy))
                    .map(Self::Line)
                    .map_err(curve_at(at))
            }
            Curve2Kind::Circle => {
                let frame = Frame2::take(r)?;
                let radius = take_length(r)?;
                let sense = take_sense(r)?;
                Circle2::new(frame, radius, sense)
                    .map(Self::Circle)
                    .map_err(curve_at(at))
            }
            Curve2Kind::Ellipse => {
                let frame = Frame2::take(r)?;
                let (a, b) = (take_length(r)?, take_length(r)?);
                let sense = take_sense(r)?;
                Ellipse2::new(frame, a, b, sense)
                    .map(Self::Ellipse)
                    .map_err(curve_at(at))
            }
            Curve2Kind::Parabola => {
                let frame = Frame2::take(r)?;
                let focal = take_length(r)?;
                let sense = take_sense(r)?;
                Parabola2::new(frame, focal, sense)
                    .map(Self::Parabola)
                    .map_err(curve_at(at))
            }
            Curve2Kind::Hyperbola => {
                let frame = Frame2::take(r)?;
                let (a, b) = (take_length(r)?, take_length(r)?);
                let sense = take_sense(r)?;
                Hyperbola2::new(frame, a, b, sense)
                    .map(Self::Hyperbola)
                    .map_err(curve_at(at))
            }
            Curve2Kind::Nurbs => {
                r.line();
                Ok(Self::Nurbs(Arc::new(NurbsCurve::take(r)?)))
            }
            Curve2Kind::AngleLine => {
                let arcs = take_arcs(r)?;
                let axis = take_axis(r)?;
                let start = r.f64()?;
                let sense = take_sense(r)?;
                let [other, rate] = take_n::<2, _>(r)?;
                let line = if arcs.is_mobius() && rate == 0.0 {
                    // The offset follows (a single arc's line has no rate).
                    AngleLine2::on_arc(arcs, r.f64()?, axis, start, sense, other)
                } else {
                    // A rate on a single arc is refused by `new`.
                    AngleLine2::new(arcs, axis, start, sense, other, rate)
                };
                line.map(Self::AngleLine).map_err(curve_at(at))
            }
            Curve2Kind::AngleWave => {
                let arcs = take_arcs(r)?;
                let start = r.f64()?;
                let sense = take_sense(r)?;
                let [mean, c, s] = take_n::<3, _>(r)?;
                AngleWave2::new(arcs, start, sense, mean, c, s)
                    .map(Self::AngleWave)
                    .map_err(curve_at(at))
            }
            Curve2Kind::BoostLine => {
                let [t0, t1] = take_n::<2, _>(r)?;
                let pieces = r.u32()?;
                let boosts = Boosts::new(t0, t1, pieces).map_err(curve_at(at))?;
                let axis = take_axis(r)?;
                let start = r.f64()?;
                let sense = take_sense(r)?;
                let [other, rate] = take_n::<2, _>(r)?;
                BoostLine2::new(boosts, axis, start, sense, other, rate)
                    .map(Self::BoostLine)
                    .map_err(curve_at(at))
            }
            Curve2Kind::OnChart | Curve2Kind::OnChartShifted => {
                r.line();
                let curve = Curve::take(r)?;
                let chart = Chart::take(r)?;
                let at_over = r.at();
                let [min, max, ax, ay, bx, by] = take_n::<6, _>(r)?;
                let over = Extent1d::new(min, max)
                    .ok_or_else(|| ReadError::new(at_over, ReadCause::BadInterval))?;
                let reference = [Point2::new(ax, ay), Point2::new(bx, by)];
                let made = OnChart::new(curve, chart, over, reference).map_err(curve_at(at))?;
                if kind == Curve2Kind::OnChart {
                    return Ok(made.into());
                }
                let at_shift = r.at();
                let [by, stretch] = take_n::<2, _>(r)?;
                let shift = ParamShift::try_affine(by, stretch)
                    .ok_or_else(|| ReadError::new(at_shift, ReadCause::BadInterval))?;
                made.reparametrized(shift)
                    .map(Self::from)
                    .map_err(curve_at(at))
            }
        }
    }
}

/// The kind's tag, the frame, the sense, then the kind's size (a cylinder's radius, a
/// torus's major radius; the others have none).
impl Record for Chart {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        let (tag, size) = match self.kind() {
            ChartKind::Plane => (ChartTag::Plane, None),
            ChartKind::Cylinder { radius } => (ChartTag::Cylinder, Some(radius)),
            ChartKind::Cone => (ChartTag::Cone, None),
            ChartKind::Sphere => (ChartTag::Sphere, None),
            ChartKind::Torus { major } => (ChartTag::Torus, Some(major)),
            _ => return Err(no_record(w, ChartTag::RECORD)),
        };
        w.tag(tag);
        self.frame().put(w)?;
        put_sense(w, self.sense());
        match size {
            Some(l) => put_length(w, l),
            None => Ok(()),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let tag: ChartTag = r.tag()?;
        let at = r.at();
        let frame = Frame::take(r)?;
        let sense = take_sense(r)?;
        let kind = match tag {
            ChartTag::Plane => ChartKind::Plane,
            ChartTag::Cylinder => ChartKind::Cylinder {
                radius: take_length(r)?,
            },
            ChartTag::Cone => ChartKind::Cone,
            ChartTag::Sphere => ChartKind::Sphere,
            ChartTag::Torus => ChartKind::Torus {
                major: take_length(r)?,
            },
        };
        Chart::new(frame, sense, kind).map_err(curve_at(at))
    }
}

// ---- surfaces ----------------------------------------------------------------------------

/// The most surfaces one may be read or written inside, itself counted: an offset's base, a
/// blend's support and what it stands for or rolled off may each be another offset or blend, and
/// each is a call of the reader inside the last. Offsets nest to three, and a round on rounds on
/// rounds takes a level each; past this one it is refused by both ([`ReadCause::TooDeep`],
/// [`WriteCause::TooDeep`]).
const MOST_NESTED: u32 = 32;

/// The kind's tag, then its frame, sizes and sense (a plane has a frame only), or a NURBS
/// surface's record. One inside more than [`MOST_NESTED`] others is refused before anything is
/// read or written of it.
impl Record for Surface {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        if *w.depth() >= MOST_NESTED {
            let limit = MOST_NESTED;
            return Err(WriteError::new(w.at(), WriteCause::TooDeep { limit }));
        }
        *w.depth() += 1;
        let done = put_surface(self, w);
        *w.depth() -= 1;
        done
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        if *r.depth() >= MOST_NESTED {
            let limit = MOST_NESTED;
            return Err(ReadError::new(r.at(), ReadCause::TooDeep { limit }));
        }
        *r.depth() += 1;
        let got = take_surface(r);
        *r.depth() -= 1;
        got
    }
}

/// [`Surface`]'s record.
fn put_surface<S: Sink>(surface: &Surface, w: &mut S) -> Result<(), WriteError> {
    match surface {
        Surface::Plane(p) => {
            w.tag(SurfaceKind::Plane);
            p.frame().put(w)
        }
        Surface::Cylinder(c) => {
            w.tag(SurfaceKind::Cylinder);
            c.frame().put(w)?;
            put_length(w, c.radius())?;
            put_sense(w, c.sense());
            Ok(())
        }
        Surface::Cone(c) => {
            w.tag(SurfaceKind::Cone);
            c.frame().put(w)?;
            put_length(w, c.radius())?;
            w.f64(c.half_angle())?;
            put_sense(w, c.sense());
            Ok(())
        }
        Surface::Sphere(s) => {
            w.tag(SurfaceKind::Sphere);
            s.frame().put(w)?;
            put_length(w, s.radius())?;
            put_sense(w, s.sense());
            Ok(())
        }
        Surface::Torus(t) => {
            w.tag(SurfaceKind::Torus);
            t.frame().put(w)?;
            put_length(w, t.major())?;
            put_length(w, t.minor())?;
            put_sense(w, t.sense());
            Ok(())
        }
        Surface::Nurbs(n) => {
            w.tag(SurfaceKind::Nurbs);
            w.line();
            n.put(w)
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) if !b.base().blend().two_sided() => {
                let kind = match b.base().blend().hold_line().map(|h| h.section) {
                    Some(HoldSection::GreatCircle) => SurfaceKind::BlendHoldLine,
                    _ => SurfaceKind::BlendHoldEnvelope,
                };
                w.tag(kind);
                w.line();
                crate::blend::put_hold_line(w, b)
            }
            Definition::Blend(b) if !b.base().blend().spine().is_single() => {
                w.tag(SurfaceKind::BlendSpined);
                w.line();
                crate::blend::put_pieces(w, b.base().blend().spine())?;
                w.line();
                put_blend_face(w, b)
            }
            Definition::Blend(b) => put_blend_face(w, b),
            Definition::Sweep(s) if matches!(s.motion(), Motion::Screw(_) | Motion::Path(_)) => {
                w.tag(SurfaceKind::Sweep);
                w.line();
                crate::sweep::put_face(w, p)
            }
            Definition::Offset(_) => {
                w.tag(SurfaceKind::Offset);
                w.line();
                crate::offset::put_face(w, p)
            }
            Definition::Revolution(_) => {
                w.tag(SurfaceKind::Revolution);
                w.line();
                crate::revolution::put_face(w, p)
            }
            Definition::DraftWall(_) => {
                w.tag(SurfaceKind::DraftWall);
                w.line();
                crate::draft::put_face(w, p)
            }
            Definition::Extrusion(_) => {
                w.tag(SurfaceKind::Extrusion);
                w.line();
                crate::extrusion::put_face(w, p)
            }
            _ => Err(no_record(w, SurfaceKind::RECORD)),
        },
        _ => Err(no_record(w, SurfaceKind::RECORD)),
    }
}

/// The surface [`put_surface`] wrote.
fn take_surface<R: Source>(r: &mut R) -> Result<Surface, ReadError> {
    let kind: SurfaceKind = r.tag()?;
    let at = r.at();
    match kind {
        SurfaceKind::Plane => Ok(Surface::Plane(Plane::new(Frame::take(r)?))),
        SurfaceKind::Cylinder => {
            let frame = Frame::take(r)?;
            let radius = take_length(r)?;
            let sense = take_sense(r)?;
            Cylinder::new(frame, radius, sense)
                .map(Surface::Cylinder)
                .map_err(surface_at(at))
        }
        SurfaceKind::Cone => {
            let frame = Frame::take(r)?;
            let radius = take_length(r)?;
            let half_angle = r.f64()?;
            let sense = take_sense(r)?;
            Cone::new(frame, radius, half_angle, sense)
                .map(Surface::Cone)
                .map_err(surface_at(at))
        }
        SurfaceKind::Sphere => {
            let frame = Frame::take(r)?;
            let radius = take_length(r)?;
            let sense = take_sense(r)?;
            Sphere::new(frame, radius, sense)
                .map(Surface::Sphere)
                .map_err(surface_at(at))
        }
        SurfaceKind::Torus => {
            let frame = Frame::take(r)?;
            let (major, minor) = (take_length(r)?, take_length(r)?);
            let sense = take_sense(r)?;
            // Equal radii are a horn torus, which has its own constructor.
            let torus = if major.mm().to_bits() == minor.mm().to_bits() {
                Torus::horn(frame, major, sense)
            } else {
                Torus::new(frame, major, minor, sense)
            };
            torus.map(Surface::Torus).map_err(surface_at(at))
        }
        SurfaceKind::Nurbs => {
            r.line();
            Ok(Surface::Nurbs(Arc::new(NurbsSurface::take(r)?)))
        }
        SurfaceKind::Blend => {
            r.line();
            crate::blend::take_rebuilt(r, at)
        }
        SurfaceKind::BlendNet
        | SurfaceKind::BlendAcross
        | SurfaceKind::BlendRevolved
        | SurfaceKind::BlendCoarse => take_blend_face(r, kind, at, None),
        SurfaceKind::BlendSpined => {
            r.line();
            let pieces = crate::blend::take_pieces(r)?;
            r.line();
            let at_kind = r.at();
            let inner: SurfaceKind = r.tag()?;
            if !matches!(
                inner,
                SurfaceKind::BlendNet
                    | SurfaceKind::BlendAcross
                    | SurfaceKind::BlendRevolved
                    | SurfaceKind::BlendCoarse
            ) {
                return Err(ReadError::new(
                    at_kind,
                    ReadCause::NonCanonical {
                        record: "blend_spined",
                    },
                ));
            }
            take_blend_face(r, inner, at, Some(pieces))
        }
        SurfaceKind::BlendHoldLine | SurfaceKind::BlendHoldEnvelope => {
            let (since, section) = if kind == SurfaceKind::BlendHoldEnvelope {
                (43, HoldSection::Envelope)
            } else {
                (41, HoldSection::GreatCircle)
            };
            if r.version().is_some_and(|v| v < since) {
                return Err(ReadError::new(
                    at,
                    ReadCause::BadTag {
                        record: SurfaceKind::RECORD,
                        found: kind.code().into(),
                    },
                ));
            }
            r.line();
            crate::blend::take_hold_line(r, at, section)
        }
        SurfaceKind::Sweep => {
            r.line();
            crate::sweep::take_face(r, at)
        }
        SurfaceKind::Offset => {
            r.line();
            crate::offset::take_face(r, at)
        }
        SurfaceKind::Revolution => {
            r.line();
            crate::revolution::take_face(r, at)
        }
        SurfaceKind::DraftWall => {
            r.line();
            crate::draft::take_face(r, at)
        }
        SurfaceKind::Extrusion => {
            r.line();
            crate::extrusion::take_face(r, at)
        }
    }
}

/// A blend's face of kind `blend_net`, `blend_across`, `blend_revolved` or `blend_coarse`:
/// its tag, then its fields.
fn put_blend_face<S: Sink>(w: &mut S, b: &scx_surface::BlendSurface) -> Result<(), WriteError> {
    if b.base().revolved_run().is_some() {
        w.tag(SurfaceKind::BlendRevolved);
        w.line();
        return crate::blend::put_revolved(w, b);
    }
    if b.base().reserve().is_some() {
        w.tag(SurfaceKind::BlendCoarse);
        w.line();
        return crate::blend::put_coarse(w, b);
    }
    match b.across() {
        None => {
            w.tag(SurfaceKind::BlendNet);
            w.line();
            crate::blend::put_face(w, b)
        }
        Some(across) => {
            w.tag(SurfaceKind::BlendAcross);
            w.line();
            crate::blend::put_face(w, b)?;
            w.f64(across.min())?;
            w.f64(across.max())
        }
    }
}

/// The face [`put_blend_face`] wrote under `kind`, its tag read, its spine run on along
/// `pieces` where a `blend_spined` face holds it.
fn take_blend_face<R: Source>(
    r: &mut R,
    kind: SurfaceKind,
    at: usize,
    pieces: Option<crate::blend::Pieces>,
) -> Result<Surface, ReadError> {
    r.line();
    match kind {
        SurfaceKind::BlendAcross => crate::blend::take_face(r, at, true, pieces),
        SurfaceKind::BlendRevolved => crate::blend::take_revolved(r, at, pieces),
        SurfaceKind::BlendCoarse => crate::blend::take_coarse(r, at, pieces),
        _ => crate::blend::take_face(r, at, false, pieces),
    }
}
