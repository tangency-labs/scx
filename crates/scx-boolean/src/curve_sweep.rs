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
//!   exact NURBS form's extrusion (the pin's Bezier). A NURBS piece (or open conic's form)
//!   lying in a plane that holds the sweep is plane strips of that plane, one per part between
//!   its folds, as a flat conic's (PF2792). An open chain's ends run on along their tangents
//!   until they pass the box across the sweep.
//! - [`sweep_between`]: a closed chain's pieces as [`sweep`] sweeps them, each strip ending at
//!   given heights below and above its curve ([`Heights`]), to cut only what lies near the curve.
//! - [`loop_turn`]: which way a closed chain's polyline turns about the sweep, so which side
//!   of each sheet is inside it; `None` where its view crosses itself or encloses nothing.
//!
//! Every surface's front is the curve's left as the sweep sees it, the sweep direction
//! crossed with the direction of travel. The pin writes its arcs about other axes as rational
//! Bézier quarter pieces and its pieces in record form; here the curve itself is extruded, the
//! same point set, exact. The sheet is not assembled into a body here: a caller writes the
//! surfaces as a sheet's faces and splits with it ([`split_faces`](crate::split_faces)).

use std::borrow::Cow;
use std::sync::Arc;

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_algo::bernstein::{Bernstein2, MAX_DEGREE, RootLimits, bernstein_roots};
use scx_algo::geom::least_width::{Facing, NoWidth, least_width};
use scx_curve::arcs::Arcs;
use scx_curve::{Curve, CurveError, HeightReach, enclosure_units};
use scx_num::binomial::binomial;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::bezier::{HomogeneousSpan, bezier_spans, split};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, weights_near_one};
use scx_planar::{PlanarError, Region, Segment, nurbs_segments};
use scx_surface::{Cylinder, Extrusion, Plane, Procedural, ProceduralError, Surface};

use crate::imprint_curves::segment;
use crate::planar::local;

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
    /// is not finite, or for [`sweep_between`] two knots of it are too near 0 and each other to
    /// read the curve between them (within `2^-900`).
    NotFinite(usize),
    /// A piece (by index) has no length, or runs along the sweep so its sweep has no area.
    AlongSweep(usize),
    /// An end of an open chain has a tangent along the sweep (or none), so it cannot run on
    /// across it: `0` for the start, `1` for the end.
    EndAlongSweep(usize),
    /// A piece (by index) of the chain given to [`sweep_between`] ends further than the
    /// resolution from the start of the next, or the last piece from the start of the first.
    Open(usize),
    /// The heights given to [`sweep_between`]: one is negative or not finite, or the two
    /// together are less than the resolution.
    Heights,
    /// The whole chain given to [`sweep_between`] lies within the resolution of one plane that
    /// holds the sweep: its strips would lie on each other in that plane and enclose nothing.
    OwnPlane,
    /// A flat strip of [`sweep_between`] (by its piece's index) is thinner than the resolution
    /// somewhere (its piece runs along the sweep there, or nearly, for the heights asked), or a
    /// side of it is no longer than that, as past the last place a curved piece turns back
    /// across the sweep where it ends just behind it.
    ThinStrip(usize),
}

/// Why a curve is not swept yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepUnsupported {
    /// A piece (by index) is a parabola or a hyperbola: no extrusion of it is built.
    Generator(usize),
    /// A NURBS piece (by index) lying in a plane that holds the sweep has places where its
    /// tangent runs along the sweep (folds) that are not told apart: two closer than the root
    /// finder resolves, a tangent along the sweep where the curve does not turn back, a
    /// degree past the root finder's, or weights so far apart that a float does not hold what
    /// their products say.
    Folds(usize),
    /// A curved piece (by index) lying in a plane that holds the sweep has a form no planar
    /// region's side takes (a rational curve past degree 2, a degree past
    /// [`scx_planar::MAX_BEZIER_DEGREE`]), so its strip between two heights is not written.
    FlatForm(usize),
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

/// Why [`sweep_between`] gave no strips.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum HeightError {
    /// The chain has no such strips, or not yet.
    Sweep(SweepError),
    /// The work ran past the budget.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped(Stopped),
}

impl From<SweepError> for HeightError {
    fn from(e: SweepError) -> Self {
        Self::Sweep(e)
    }
}

impl From<SweepRefusal> for HeightError {
    fn from(r: SweepRefusal) -> Self {
        Self::Sweep(r.into())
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

/// How far a strip of [`sweep_between`] runs from its curve, each measured along the sweep from
/// the curve's own point, whatever way the curve runs there: a point `C` of the curve sweeps the
/// segment from `C - below dir` to `C + above dir`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Heights {
    /// How far against the sweep direction: 0 or more (0: the strip ends on its curve).
    pub below: Length,
    /// How far along the sweep direction: 0 or more.
    pub above: Length,
}

/// One piece's strip between two heights ([`sweep_between`]).
#[derive(Debug, Clone, PartialEq)]
pub struct HeightStrip {
    /// The surface, as [`sweep`] gives it, and the box of its `u` and `v` that holds the strip
    /// (never `None`).
    pub swept: Swept,
    /// The strip itself in the surface's `(u, v)` where the surface is a plane: its sides are the
    /// curve at the two heights and the sweep's lines through the curve's ends, so it is a
    /// rectangle only for a line square to the sweep. `None` where the strip is the whole box (a
    /// cylinder's or an extrusion's).
    pub region: Option<Region>,
}

/// A piece's strip as [`piece_strips`] gives it.
struct Strip {
    swept: Swept,
    /// The piece whose two moved copies are the strip's sides, for a flat strip between two
    /// heights: `swept` is then its chord's strip without end.
    flat: Option<Piece>,
}

/// How far the strips run along the sweep.
#[derive(Clone, Copy)]
enum Run<'a> {
    /// Past this box, or without end.
    Past(&'a Extent3d),
    /// From `-below` to `above` of the curve.
    Between { below: f64, above: f64 },
}

/// The closed chain `pieces` (each piece's end the next one's start, the last one's end the
/// first one's start) swept along the unit `dir` as [`sweep`] sweeps it, but every strip ending
/// at `heights` from its own curve: `below` against `dir`, `above` along it. A sheet that short
/// splits a face only where the curve lies on it, and leaves a far side the sweep would reach
/// too. For a side that is to run past the whole body, give a height that does
/// ([`reach_past`]).
///
/// One [`HeightStrip`] per piece, in order (a circle or ellipse arc over more than a turn of
/// quarter arcs gives one per turn, a curved piece in a plane that holds `dir` one per part
/// between the places it turns back across the sweep), each surface's front the curve's left as with [`sweep`]:
///
/// - a line, and a curved piece lying in a plane that holds `dir`, sweep a part of that plane,
///   given exactly by [`HeightStrip::region`]: the curve at the two heights and the two lines
///   along `dir` through its ends. A line leaning to the sweep gives a parallelogram, a curved
///   piece a band with two curved sides. Where a curved piece turns back, its two bands end on
///   one line and lie on each other beside it, as the sheet the curve sweeps is folded there;
///   a face the curve lies on is touched there, not crossed, so see that the heights end
///   before the sweep meets the face again;
/// - an arc about an axis exactly along `dir` a cylinder's box, any other piece its extrusion's
///   box: every point of the curve runs the same two heights.
///
/// At a corner of the chain the two strips end on one line, from `below` under the corner to
/// `above` over it, or on two as far apart as the two pieces' ends are there, which is at most the
/// resolution: the heights are the curve's own, so neither strip runs past the other.
///
/// `res` is the document's resolution. The work is paid from `budget` before it is done, and `stop`
/// is asked each time: every strip and every part of a curved flat piece, each reading of a
/// spline's control points (for each part it is cut into, those of the spans it lies on), and the
/// pairs of a flat strip's sides that may touch.
///
/// # Errors
///
/// [`HeightError::Exhausted`] and [`HeightError::Stopped`]; else [`HeightError::Sweep`] of a
/// [`SweepRefusal`] (`Refused`): no pieces, numbers not finite; [`SweepRefusal::Open`] for a
/// chain with a gap wider than `res` at any join, the last to the first included;
/// [`SweepRefusal::Heights`]; [`SweepRefusal::OwnPlane`] where `dir` lies in the plane of the whole
/// chain (one thicker than twice `res` is never refused so); [`SweepRefusal::AlongSweep`] for a piece of no length
/// or a line along `dir`; [`SweepRefusal::ThinStrip`] where a flat strip narrows below the
/// resolution; [`SweepUnsupported::FlatForm`] and [`SweepUnsupported::Folds`].
pub fn sweep_between(
    pieces: &[Piece],
    dir: UnitVec3,
    heights: Heights,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<HeightStrip>, HeightError> {
    let zone = res.zone().mm();
    for p in pieces {
        charged(budget, stop, enclosure_units(&p.curve))?;
    }
    chain_ends(pieces)?;
    let next = pieces.iter().skip(1).chain(pieces.first());
    for (i, (p, next)) in pieces.iter().zip(next).enumerate() {
        if p.end().distance(next.start()) > zone {
            return Err(SweepRefusal::Open(i).into());
        }
    }
    let (below, above) = (heights.below.mm(), heights.above.mm());
    let tall = below + above;
    if !(below >= 0.0 && above >= 0.0 && tall.is_finite() && tall >= zone) {
        return Err(SweepRefusal::Heights.into());
    }
    if in_own_plane(pieces, dir, zone, budget, stop)? {
        return Err(SweepRefusal::OwnPlane.into());
    }
    let mut pay = |units: u64| charged(budget, stop, units);
    let run = Run::Between { below, above };
    let mut out = Vec::with_capacity(pieces.len());
    let mut strips = Vec::new();
    for (i, p) in pieces.iter().enumerate() {
        piece_strips(
            p,
            (p.start(), p.end()),
            dir,
            run,
            res,
            i,
            &mut pay,
            &mut strips,
        )?;
        for Strip { swept, flat } in strips.drain(..) {
            out.push(match flat {
                Some(piece) => flat_between(&piece, swept, [below, above], res, i, &mut pay)?,
                None => HeightStrip {
                    swept,
                    region: None,
                },
            });
        }
    }
    Ok(out)
}

/// `units` of work about to be done, paid from `budget` where `stop` is not set.
fn charged(budget: &mut Budget, stop: &Stop, units: u64) -> Result<(), HeightError> {
    stop.check().map_err(HeightError::Stopped)?;
    budget.charge(units).map_err(HeightError::Exhausted)
}

/// The first and the last piece of a chain whose pieces' spans and ends are finite.
fn chain_ends(pieces: &[Piece]) -> Result<(&Piece, &Piece), SweepRefusal> {
    let (Some(first), Some(last)) = (pieces.first(), pieces.last()) else {
        return Err(SweepRefusal::NoPieces);
    };
    for (i, p) in pieces.iter().enumerate() {
        if !(p.span.min().is_finite()
            && p.span.max().is_finite()
            && p.start().is_finite()
            && p.end().is_finite())
        {
            return Err(SweepRefusal::NotFinite(i));
        }
    }
    Ok((first, last))
}

/// A part of the piece `piece` (by index) of a chain, as [`in_own_plane`] reads it: `curve` over `span`.
struct Stretch {
    curve: Curve,
    span: Extent1d,
    piece: usize,
}

/// The stretches of the piece `p` (index `i`): the piece itself, or for a spline the part between
/// each two knots of its span, its parameter counted from the part's start
/// ([`NurbsCurve::piece_from`]). Between two knots a few floats apart, or none, there are too few
/// parameters on the spline itself to read it at, however far it runs there.
fn stretches(
    p: &Piece,
    i: usize,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<Stretch>,
) -> Result<(), HeightError> {
    let Curve::Nurbs(n) = &p.curve else {
        out.push(Stretch {
            curve: p.curve.clone(),
            span: p.span,
            piece: i,
        });
        return Ok(());
    };
    let (t0, t1) = (p.span.min(), p.span.max());
    let mut part = |a: f64, b: f64| -> Result<(), HeightError> {
        charged(budget, stop, enclosure_units(&p.curve))?;
        // Far above the smallest floats, so that the points between are apart.
        let span = Extent1d::new(0.0, b - a).filter(|s| s.max() > SHORTEST);
        let local = n.piece_from(a, b);
        let (span, local) = span.zip(local).ok_or(SweepRefusal::NotFinite(i))?;
        out.push(Stretch {
            curve: Curve::Nurbs(Arc::new(local)),
            span,
            piece: i,
        });
        Ok(())
    };
    let mut a = t0;
    for (b, _) in n.knot_vector().breakpoints_from(t0) {
        if b >= t1 {
            break;
        }
        if b > a {
            part(a, b)?;
            a = b;
        }
    }
    part(a, t1)
}

/// The shortest stretch between two knots that is read: `2^-900`.
const SHORTEST: f64 = f64::from_bits((1023 - 900) << 52);

/// How many steps [`plane_points`] reads an arc at, over its span or one turn of it.
const ARC_STEPS: u32 = 32;

/// Points of the stretch `s` that tell how thick it is, whatever way that is asked: a line's ends,
/// an arc's [`ARC_STEPS`] even steps, and of a spline between two knots its ends and `4 d`
/// Chebyshev points (`d` its degree; the ends alone of a straight one). They belong to the
/// stretch, so how fast the spline runs over it changes nothing.
///
/// A height of the points along any way is a polynomial of degree `d` over a stretch whose weights
/// are equal, and one no larger than 1 at those points is no larger than `1 / cos(pi / 8) = 1.083`
/// anywhere on it. An arc reaches past its steps by less than a hundredth.
fn plane_points(
    s: &Stretch,
    budget: &mut Budget,
    stop: &Stop,
    points: &mut Vec<Point3>,
) -> Result<(), HeightError> {
    let (curve, t0, t1) = (&s.curve, s.span.min(), s.span.max());
    let from = points.len();
    points.extend([curve.point(t0), curve.point(t1)]);
    match curve {
        Curve::Line(_) => {}
        Curve::Nurbs(n) => {
            let nodes = if n.degree() < 2 { 0 } else { 4 * n.degree() };
            charged(
                budget,
                stop,
                enclosure_units(curve).saturating_mul(nodes as u64 + 1),
            )?;
            points.extend((0..nodes).map(|k| {
                let x = fmath::cos((k as f64 + 0.5) * PI / nodes as f64);
                curve.point(t0 + (t1 - t0) * (0.5 + 0.5 * x))
            }));
        }
        _ => {
            charged(budget, stop, ARC_STEPS.into())?;
            // A conic's points are all met in one turn; over more, steps could fall on one point.
            let long = if conic_axes(curve).is_some() {
                (t1 - t0).min(TAU)
            } else {
                t1 - t0
            };
            points.extend((1..ARC_STEPS).map(|k| {
                let t = t0 + long * f64::from(k) / f64::from(ARC_STEPS);
                curve.point(t.min(t1))
            }));
        }
    }
    if points.iter().skip(from).all(|q| q.is_finite()) {
        Ok(())
    } else {
        Err(SweepRefusal::NotFinite(s.piece).into())
    }
}

/// Whether every point of `pieces` lies within `zone` of one plane that holds the unit `dir`: the
/// chain lies between two planes along `dir` no more than twice `zone` apart.
///
/// - **No** is said where points of the chain ([`plane_points`]) are proved to fit between no such
///   planes, whatever way they face ([`least_width`]).
/// - **Yes** is said only of the whole chain: every stretch of each piece is read, enclosed, square to
///   the narrowest planes of those points ([`Curve::heights_over`]). Never of the points alone, also
///   where they all fall on one.
/// - The planes facing that way may be too near for a chain that others would just hold. That takes
///   one more than nine tenths of twice `zone` thick, by [`plane_points`]'s bounds, or a spline with
///   unequal weights; it is then said not to lie in a plane.
fn in_own_plane(
    pieces: &[Piece],
    dir: UnitVec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, HeightError> {
    let mut chain: Vec<Stretch> = Vec::new();
    for (i, p) in pieces.iter().enumerate() {
        stretches(p, i, budget, stop, &mut chain)?;
    }
    let mut points: Vec<Point3> = Vec::new();
    for s in &chain {
        plane_points(s, budget, stop, &mut points)?;
    }
    let Some(&first) = points.first() else {
        return Ok(false);
    };
    let d = dir.as_vec();
    // Three readings of the points, and what they are read again for costs its own.
    charged(budget, stop, (points.len() as u64 * 3).div_ceil(64))?;
    let farthest = |far: &dyn Fn(Point3) -> f64| {
        points
            .iter()
            .map(|q| (*q, far(*q)))
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap_or((first, 0.0))
    };
    let (one, _) = farthest(&|q| (q - first).cross(d).length());
    let (two, _) = farthest(&|q| (q - one).cross(d).length());
    let any = if d.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    // Square to `dir`, and to the way across it between the two; any such way where all the points
    // are on one line along `dir`.
    let Some(square) = (two - one)
        .cross(d)
        .normalized()
        .or_else(|| any.cross(d).normalized())
    else {
        return Ok(false);
    };
    let (_, off) = farthest(&|q| (q - one).dot(square.as_vec()).abs());
    // perf: planes along `dir` that hold three points are no nearer than the least height of their
    // triangle seen along it: twice its area, `long off`, over its longest side. No point is further
    // from `one` than `two` is, so that side is at most `2 long`. Most chains are told here.
    if off > 4.0 * zone * (1.0 + 1e-9) {
        return Ok(false);
    }
    let fine = 1e-3 * zone;
    let facing = match least_width(&points, square, Facing::About(dir), fine, budget, stop) {
        Ok(narrow) if narrow.at_least > 2.0 * zone => return Ok(false),
        Ok(narrow) => narrow.normal,
        // On one line along `dir`, planes facing any way hold them.
        Err(NoWidth::OnOneLine) => square,
        Err(NoWidth::Exhausted { budget, .. }) => return Err(HeightError::Exhausted(budget)),
        Err(NoWidth::Stopped) => return Err(HeightError::Stopped(Stopped)),
        Err(_) => return Err(SweepRefusal::NotFinite(0).into()),
    };
    let mut held: Option<HeightReach> = None;
    for s in &chain {
        charged(budget, stop, 1)?;
        let reach = s
            .curve
            .heights_over(s.span, first, facing, fine, budget, stop)
            .map_err(|e| match e {
                CurveError::Exhausted(e) => HeightError::Exhausted(e),
                CurveError::Stopped => HeightError::Stopped(Stopped),
                _ => SweepRefusal::NotFinite(s.piece).into(),
            })?;
        // A spline with a weight that is not positive has no such bounds: no plane is told.
        let Some(reach) = reach else {
            return Ok(false);
        };
        held = Some(held.map_or(reach, |h| h.hull(reach)));
    }
    Ok(held.is_some_and(|h| h.span().hi <= 2.0 * zone))
}

/// The chain `pieces` (each piece's end the next one's start) swept along the unit `dir`
/// across the box `reach`: one [`Swept`] per piece, in order, and for an open chain whose end
/// piece is not a line a line before it or after it. A circle or ellipse extruded over more
/// than a turn of quarter arcs gives one per turn; one whose plane holds `dir` gives one plane
/// strip per part between its folds ([`flat_strips`]; an end part thinner than the zone of
/// `res`, the document's resolution, inside its neighbour's band is left out). An open
/// chain's ends run on along their
/// tangents until they have passed the box across the sweep (an end line is lengthened);
/// a chain whose last end is within a billionth of its size of its start ([`closes`]) is
/// closed.
///
/// # Errors
///
/// [`SweepRefusal`] (`Refused`): no pieces, numbers not finite, a piece of no length or along
/// `dir`, an open end whose tangent runs along `dir`. [`SweepUnsupported::Generator`] is not
/// reached: a parabola or hyperbola piece is extruded as its exact form.
pub fn sweep(
    pieces: &[Piece],
    dir: UnitVec3,
    reach: &Extent3d,
    res: Resolution,
) -> Result<Vec<Swept>, SweepError> {
    let (first, last) = chain_ends(pieces)?;
    if !(reach.min().is_finite() && reach.max().is_finite()) {
        return Err(SweepRefusal::NotFinite(0).into());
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
    let mut out: Vec<Strip> = Vec::with_capacity(n + 2);
    // A non-line first piece gets a line from its run-on point; a line is lengthened.
    let lead = ends[0].filter(|_| !matches!(first.curve, Curve::Line(_)));
    if let Some(a) = lead {
        out.push(whole(
            line_strip(a, s0, d).ok_or(SweepRefusal::AlongSweep(0))?,
        ));
    }
    for (i, p) in pieces.iter().enumerate() {
        // An open chain's end line is lengthened.
        let a = if i == 0 { ends[0] } else { None };
        let b = if i + 1 == n { ends[1] } else { None };
        let line = (a.unwrap_or_else(|| p.start()), b.unwrap_or_else(|| p.end()));
        // `sweep` is not given a budget: nothing is paid.
        let mut free = |_: u64| Ok::<(), SweepError>(());
        piece_strips(p, line, dir, Run::Past(reach), res, i, &mut free, &mut out)?;
    }
    let tail = ends[1].filter(|_| !matches!(last.curve, Curve::Line(_)));
    if let Some(b) = tail {
        out.push(whole(
            line_strip(s1, b, d).ok_or(SweepRefusal::AlongSweep(n - 1))?,
        ));
    }
    Ok(out.into_iter().map(|s| s.swept).collect())
}

/// A strip that is all of its surface's `u` and `v` ranges.
const fn whole(swept: Swept) -> Strip {
    Strip { swept, flat: None }
}

/// Why a piece's strips are not made: [`SweepError`], or for a caller that pays for them
/// [`HeightError`].
trait Halts: From<SweepError> + From<SweepRefusal> {}

impl<E: From<SweepError> + From<SweepRefusal>> Halts for E {}

/// The work of one pass over the control points of `net`.
fn net_units(net: &NurbsCurve<3>) -> u64 {
    (net.points().len() as u64).saturating_mul(net.degree() as u64 + 1)
}

/// The piece `p` (index `i`) swept along `dir` as far as `run` says, its strips added to `out`,
/// each paid by `pay` before it is made.
/// `line` is the ends a line piece is swept between: its own, or longer at an open chain's end.
#[expect(
    clippy::too_many_arguments,
    reason = "one piece's sweep, named at two calls"
)]
fn piece_strips<E: Halts>(
    p: &Piece,
    line: (Point3, Point3),
    dir: UnitVec3,
    run: Run<'_>,
    res: Resolution,
    i: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
    out: &mut Vec<Strip>,
) -> Result<(), E> {
    let d = dir.as_vec();
    pay(1)?;
    match &p.curve {
        Curve::Line(_) => {
            let strip = line_strip(line.0, line.1, d).ok_or(SweepRefusal::AlongSweep(i))?;
            out.push(Strip {
                swept: strip,
                flat: matches!(run, Run::Between { .. }).then(|| p.clone()),
            });
            return Ok(());
        }
        Curve::Circle(c) => {
            if let Some(mut strip) = arc_strip(c, p.span, dir) {
                if let Run::Between { below, above } = run {
                    // [`arc_strip`] turns the cylinder's front to the arc's left, so its axis
                    // (its frame's z turned by its sense) runs against the sweep whichever way
                    // the arc turns: moved by `h` along `dir`, the arc is at `v = -h`.
                    strip.v = Some(Extent1d::new(-above, below).ok_or(SweepRefusal::Heights)?);
                }
                out.push(whole(strip));
                return Ok(());
            }
        }
        _ => {}
    }
    // Decided up front from the conic's plane: the extrusion would be refused as flat.
    if let Some((_, a, b)) = conic_axes(&p.curve)
        && Extrusion::conic_runs_flat(a, b, d)
    {
        let parts = conic_parts(p, (a, b), d, i, pay)?;
        return match run {
            Run::Past(_) => Ok(flat_strips(p, parts, d, res, i, out)?),
            Run::Between { .. } => {
                let parts: Vec<_> = parts.iter().map(|(from, to, _)| (*from, *to)).collect();
                flat_curved(p, &parts, d, i, pay, out)
            }
        };
    }
    match &p.curve {
        Curve::Parabola(_) | Curve::Hyperbola(_) => {
            nurbs_piece(&open_conic_form(p, i)?, d, run, res, i, pay, out)
        }
        Curve::Nurbs(_) => nurbs_piece(p, d, run, res, i, pay, out),
        _ => extruded(p, d, run, i, pay, out),
    }
}

/// The strips between two heights of the flat curved piece `p` (index `i`): one for each of
/// `parts`, the stretches of it on which it runs across the unit `dir` one way; a spline is on even
/// knots ([`evenly_knotted`]). Refused where
/// they leave a stretch out, one that runs across by no more than rounding: the strips would
/// not meet there.
fn flat_curved<E: Halts>(
    p: &Piece,
    parts: &[(f64, f64)],
    dir: Vec3,
    i: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
    out: &mut Vec<Strip>,
) -> Result<(), E> {
    let mut at = p.span.min();
    for (from, to) in parts {
        if *from != at {
            return Err(SweepRefusal::ThinStrip(i).into());
        }
        at = *to;
        let span = Extent1d::new(*from, *to).ok_or(SweepRefusal::NotFinite(i))?;
        let curve = match &p.curve {
            Curve::Nurbs(n) if span != p.span => {
                Curve::Nurbs(Arc::new(even_part(n, span, i, pay)?))
            }
            curve => curve.clone(),
        };
        let part = Piece { curve, span };
        out.push(Strip {
            swept: line_strip(part.start(), part.end(), dir).ok_or(SweepRefusal::AlongSweep(i))?,
            flat: Some(part),
        });
    }
    if at != p.span.max() {
        return Err(SweepRefusal::ThinStrip(i).into());
    }
    Ok(())
}

/// The piece `p` (index `i`), which lies in the plane of its chord's strip `chord`
/// ([`line_strip`]: `u` along the unit `dir`, `v` across it) and runs across `dir` one way,
/// between `below` under it and `above` over it: the part of the plane between the piece moved
/// by `-below` and by `above` along `u` and the two lines along `u` through its ends.
fn flat_between(
    p: &Piece,
    chord: Swept,
    [below, above]: [f64; 2],
    res: Resolution,
    i: usize,
    pay: &mut impl FnMut(u64) -> Result<(), HeightError>,
) -> Result<HeightStrip, HeightError> {
    let Surface::Plane(plane) = &chord.surface else {
        return Err(SweepRefusal::AlongSweep(i).into());
    };
    if let Curve::Nurbs(n) = &p.curve {
        // Its net in the plane, and that cut into its spans.
        pay(net_units(n).saturating_mul(n.degree() as u64 + 1))?;
    }
    let along = flat_segments(p, plane.frame(), i)?;
    let at = |s: &Segment, h: f64| s.translated(Vec2::new(h, 0.0));
    let (Some(first), Some(last)) = (along.first(), along.last()) else {
        return Err(SweepRefusal::AlongSweep(i).into());
    };
    let mut sides: Vec<Segment> = along.iter().map(|s| at(s, -below)).collect();
    sides.push(Segment::line(at(last, -below).end(), at(last, above).end()));
    sides.extend(along.iter().rev().map(|s| at(s, above).reversed()));
    sides.push(Segment::line(
        at(first, above).start(),
        at(first, -below).start(),
    ));
    // The curve's own sides never cross (they are one curve moved along the lines it crosses
    // once each), so a region of finite numbers is refused only where they come within the
    // resolution, a crossing found there included.
    let region = Region::new_until(sides, vec![], res, || pay(1))?.map_err(|e| match e {
        PlanarError::Touching { .. }
        | PlanarError::Crossing { .. }
        | PlanarError::Degenerate { .. } => SweepRefusal::ThinStrip(i),
        _ => SweepRefusal::NotFinite(i),
    })?;
    let holds = region
        .outer()
        .segments()
        .iter()
        .map(Segment::bounds)
        .collect::<Option<Vec<_>>>()
        .ok_or(SweepRefusal::NotFinite(i))?;
    let range = |lo: fn(&Extent2d) -> f64, hi: fn(&Extent2d) -> f64| {
        Extent1d::new(
            holds.iter().map(lo).fold(f64::INFINITY, f64::min),
            holds.iter().map(hi).fold(f64::NEG_INFINITY, f64::max),
        )
        .ok_or(SweepRefusal::NotFinite(i))
    };
    Ok(HeightStrip {
        swept: Swept {
            u: Some(range(|b| b.min().x, |b| b.max().x)?),
            v: Some(range(|b| b.min().y, |b| b.max().y)?),
            ..chord
        },
        region: Some(region),
    })
}

/// The piece `p` (index `i`), lying in the plane of `frame`, as the segments it is there, in
/// order from its start (a NURBS curve's whole domain is its span).
fn flat_segments(p: &Piece, frame: &Frame, i: usize) -> Result<Vec<Segment>, SweepError> {
    let flat = |q: Point3| local(frame, q).0;
    match &p.curve {
        Curve::Line(_) | Curve::Circle(_) => Ok(vec![segment(&p.curve, &p.span, false, frame)]),
        Curve::Nurbs(n) => {
            let points = n
                .points()
                .iter()
                .map(|q| {
                    let q = flat(Point3::from(*q));
                    [q.x, q.y]
                })
                .collect();
            let weights = n.weights().map(<[f64]>::to_vec);
            let net = NurbsCurve::<2>::new(n.knot_vector().clone(), points, weights)
                .map_err(|_| SweepRefusal::NotFinite(i))?;
            nurbs_segments(&net).map_err(|_| SweepError::Unsupported(SweepUnsupported::FlatForm(i)))
        }
        curve => {
            let (o, a, b) =
                conic_axes(curve).ok_or(SweepError::Unsupported(SweepUnsupported::FlatForm(i)))?;
            let sense = if a.cross(b).dot(*frame.z()) > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let major = Vec2::new(a.dot(*frame.x()), a.dot(*frame.y()));
            let ends = [flat(p.start()), flat(p.end())];
            let ratio = b.length() / a.length();
            Ok(vec![Segment::ellipse(flat(o), major, ratio, ends, sense)])
        }
    }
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
/// further across), and otherwise passes it by less than its own width. An end part that runs
/// across no more than the zone of `res` and no more than its neighbour past the same fold
/// is left out too: its band lies inside the neighbour's, so the swept point set is the same,
/// and its strip would be a sheet whose sides are shorter than the resolution (PF2810).
///
/// # Errors
///
/// [`SweepRefusal::AlongSweep`] when no part has area, or a part with area has a chord
/// within 1e-9 radians of `dir` ([`line_strip`]); [`SweepRefusal::NotFinite`] for a span of
/// a billion folds or more, or one that reaches that many from the angle 0, where an angle is no longer known well enough.
fn flat_strips(
    p: &Piece,
    mut parts: Vec<(f64, f64, f64)>,
    dir: Vec3,
    res: Resolution,
    i: usize,
    out: &mut Vec<Strip>,
) -> Result<(), SweepError> {
    // An end part no wider across than the zone whose band lies inside its neighbour's past
    // the same fold (its run across no more than the neighbour's) adds nothing to the swept
    // point set: it is left out (PF2810), so no strip thinner than the resolution is written
    // (its sheet's sides would be shorter than the resolution). The first end is decided
    // first; a part left out is no neighbour.
    let zone = res.zone().mm();
    let thin_inside = |w: f64, neighbour: Option<&(f64, f64, f64)>| {
        w <= zone && neighbour.is_some_and(|n| w <= n.2)
    };
    if parts.len() > 1
        && parts
            .first()
            .is_some_and(|f| thin_inside(f.2, parts.get(1)))
    {
        parts.remove(0);
    }
    let n = parts.len();
    if n > 1
        && parts
            .last()
            .is_some_and(|l| thin_inside(l.2, parts.get(n - 2)))
    {
        parts.pop();
    }
    for (from, to, _) in parts {
        let (s, e) = (p.curve.point(from), p.curve.point(to));
        out.push(whole(
            line_strip(s, e, dir).ok_or(SweepRefusal::AlongSweep(i))?,
        ));
    }
    Ok(())
}

/// The parts of the conic piece `p` (index `i`) between its folds, each with its run across the
/// unit `dir`, those with no area left out ([`flat_strips`]; `a` and `b` its axes). One unit is
/// paid for each before it is read.
fn conic_parts<E: Halts>(
    p: &Piece,
    (a, b): (Vec3, Vec3),
    dir: Vec3,
    i: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<(f64, f64, f64)>, E> {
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
    // How many lie between is bounded, and both counts: from 2^53 on, `k + 1` is `k`.
    if !(r.is_finite() && k0.abs() < 1e9 && k1.abs() < 1e9 && k1 - k0 < 1e9) {
        return Err(SweepRefusal::NotFinite(i).into());
    }
    // g(to) - g(from) = -2 r sin(mid - fold) sin(half), exact near a fold.
    let across = |from: f64, to: f64| {
        let (mid, half) = (0.5 * (from + to), 0.5 * (to - from));
        (2.0 * r * fmath::sin(mid - fold) * fmath::sin(half)).abs()
    };
    // The parts with area, each with its run across.
    let (mut from, mut k) = (t0, k0);
    let mut parts: Vec<(f64, f64, f64)> = Vec::new();
    loop {
        pay(1)?;
        let to = if k <= k1 { fold + k * PI } else { t1 };
        // A turn computed past the span's end, by rounding, is no turn inside it.
        if to > from && to <= t1 {
            let (s, e) = (p.curve.point(from), p.curve.point(to));
            let w = across(from, to);
            if w > 1e-9 * (1.0 + s.distance(e)) {
                parts.push((from, to, w));
            }
            from = to;
        }
        if k > k1 {
            break;
        }
        k += 1.0;
    }
    if parts.is_empty() {
        return Err(SweepRefusal::AlongSweep(i).into());
    }
    Ok(parts)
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

/// The NURBS piece `p` (index `i`) swept along the unit `dir`: where its net over its span
/// lies in a plane that holds `dir` ([`flat_across`]), plane strips between its folds
/// ([`fold_strips`]), decided up front from the net; otherwise its extrusion ([`extruded`]).
///
/// The pin (`geom::curve_sweep::extruded_rows`) writes every such piece as its Bezier
/// translated along the sweep, so an in-plane piece's patch is folded where its tangent runs
/// along the sweep (PF2792). The strips are the same point set, unfolded, as a flat conic's
/// (PF2694).
fn nurbs_piece<E: Halts>(
    p: &Piece,
    dir: Vec3,
    run: Run<'_>,
    res: Resolution,
    i: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
    out: &mut Vec<Strip>,
) -> Result<(), E> {
    let Curve::Nurbs(whole) = &p.curve else {
        return extruded(p, dir, run, i, pay, out);
    };
    // The net read, and written again where its weights are scaled.
    pay(net_units(whole).saturating_mul(2))?;
    // One factor of all the weights changes no point of the curve: a power of two brings the
    // largest near one.
    let near = whole.weights_near_one();
    let in_range = near.is_some();
    let whole = match near {
        Some(Cow::Owned(n)) => Arc::new(n),
        _ => Arc::clone(whole),
    };
    // The net over the span: the whole curve's where the span is its domain.
    let form = if whole.domain() == p.span {
        whole
    } else {
        match Curve::Nurbs(whole).restrict(p.span) {
            Ok(Curve::Nurbs(n)) => n,
            Ok(_) => return extruded(p, dir, run, i, pay, out),
            Err(CurveError::Degenerate(_)) => return Err(SweepRefusal::AlongSweep(i).into()),
            Err(_) => return Err(SweepRefusal::NotFinite(i).into()),
        }
    };
    pay(net_units(&form))?;
    match flat_across(&form, dir, i)? {
        Some(w) => {
            // A weight below the normal numbers beside the largest keeps too few digits.
            if !in_range
                || form
                    .weights()
                    .is_some_and(|w| w.iter().any(|w| !w.is_normal()))
            {
                return Err(SweepError::Unsupported(SweepUnsupported::Folds(i)).into());
            }
            // From here on the curve is read, cut and measured on its own even knots only.
            let (even, parts) = net_parts(&form, w, res, i, pay)?;
            match run {
                Run::Past(_) => Ok(fold_strips(&even, w, &parts, dir, res, i, out)?),
                Run::Between { .. } => {
                    let parts: Vec<_> = parts.iter().map(|(from, to, _)| (*from, *to)).collect();
                    let flat = Piece {
                        span: even.domain(),
                        curve: Curve::Nurbs(Arc::new(even)),
                    };
                    flat_curved(&flat, &parts, dir, i, pay, out)
                }
            }
        }
        None => extruded(p, dir, run, i, pay, out),
    }
}

/// The extrusion's flat bound, 16 roundings (scx-surface `Extrusion::conic_runs_flat`): here
/// of a control point's distance off the plane against the net's size.
const FLAT: f64 = 16.0 * f64::EPSILON;

/// The unit direction across the unit `dir`, in the plane holding `dir` that every control
/// point of `net` lies in (within [`FLAT`] of the net's size off it), so every point of the
/// curve too (its weights positive); `None` for a net off every such plane, or with a weight
/// that is not positive.
///
/// # Errors
///
/// [`SweepRefusal::AlongSweep`] where every control point lies within a billionth of the net's
/// size (plus a unit) of the line along `dir` through the first, the pin's test for a curve
/// whose sweep has no area (`geom::curve_sweep::extruded_rows`).
fn flat_across(net: &NurbsCurve<3>, dir: Vec3, i: usize) -> Result<Option<Vec3>, SweepRefusal> {
    if net.weights().is_some_and(|w| w.iter().any(|w| *w <= 0.0)) {
        return Ok(None);
    }
    let points: Vec<Point3> = net.points().iter().map(|q| Point3::from(*q)).collect();
    let Some(&first) = points.first() else {
        return Ok(None);
    };
    let size = points.iter().fold(0.0_f64, |m, q| m.max(q.distance(first)));
    if !size.is_finite() {
        return Ok(None);
    }
    if points
        .iter()
        .all(|q| (*q - first).cross(dir).length() <= 1e-9 * (1.0 + size))
    {
        return Err(SweepRefusal::AlongSweep(i));
    }
    // The control point farthest across `dir` from the first gives the plane.
    let across = |q: &Point3| {
        let r = *q - first;
        r - dir * r.dot(dir)
    };
    let Some(w) = points
        .iter()
        .map(across)
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .and_then(Vec3::normalized)
    else {
        return Ok(None);
    };
    let n = w.as_vec().cross(dir);
    let flat = points
        .iter()
        .all(|q| (*q - first).dot(n).abs() <= FLAT * size);
    Ok(flat.then(|| w.as_vec()))
}

/// The NURBS piece `net` (index `i`), lying in the plane of the unit `dir` and the unit `w`
/// square to it ([`flat_across`]), swept along `dir`: one chord's [`line_strip`] per part on
/// which its run across, `g(t) = C(t).w`, is monotone, as [`flat_strips`] for a conic.
///
/// Why: on each Bezier span `g = N / W` (`N` the weighted points' runs across, `W` the
/// weights), so `g'` has the sign of a polynomial whose Bernstein coefficients are products of the
/// net's ([`slope_across`]); its roots in the span ([`bernstein_roots`]) and the knots
/// (where a curve of no more than C0 may turn back) part the span into pieces on each of which
/// `g` is monotone. Consecutive pieces running across the same way make one part, monotone
/// too; each part sweeps its chord's strip, front and all. A piece whose run across is within
/// a billionth of its size (plus a unit) of none, the no-area band [`flat_strips`] uses, is
/// left out of the parts and joins the next that runs its way; one between pieces running
/// opposite ways ends the part before it. An end part that runs across no more than the zone
/// of `res` and no more than its neighbour past the same fold is left out, as in
/// [`flat_strips`] (PF2810): its band lies inside the neighbour's.
///
/// # Errors
///
/// [`SweepRefusal::AlongSweep`] when no piece runs across, or a part's chord lies within
/// 1e-9 radians of `dir` ([`line_strip`]); [`SweepRefusal::NotFinite`] for a net not cut into
/// Bezier spans or points that do not evaluate; [`SweepUnsupported::Folds`] where a span's
/// roots are not isolated, its degree is past the root finder's or its weights are too far apart.
fn fold_strips(
    net: &NurbsCurve<3>,
    w: Vec3,
    parts: &[OneWay],
    dir: Vec3,
    res: Resolution,
    i: usize,
    out: &mut Vec<Strip>,
) -> Result<(), SweepError> {
    // Each part's run across: `g` is monotone on it.
    let mut runs: Vec<(Point3, Point3, f64)> = Vec::with_capacity(parts.len());
    for (from, to, _) in parts {
        let (s, e) = (net_point(net, *from, i)?, net_point(net, *to, i)?);
        runs.push((s, e, (e - s).dot(w).abs()));
    }
    // A thin end part inside its neighbour's band is left out (PF2810, as `flat_strips`).
    let zone = res.zone().mm();
    let thin_inside = |r: Option<&(Point3, Point3, f64)>, n: Option<&(Point3, Point3, f64)>| {
        r.zip(n).is_some_and(|(r, n)| r.2 <= zone && r.2 <= n.2)
    };
    if thin_inside(runs.first(), runs.get(1)) {
        runs.remove(0);
    }
    if thin_inside(runs.last(), runs.iter().rev().nth(1)) {
        runs.pop();
    }
    if runs.is_empty() {
        return Err(SweepRefusal::AlongSweep(i).into());
    }
    for (s, e, _) in runs {
        out.push(whole(
            line_strip(s, e, dir).ok_or(SweepRefusal::AlongSweep(i))?,
        ));
    }
    Ok(())
}

/// What a span's weights, the largest in `[1, 2)`, are multiplied by before products of two are
/// formed: `2^400`. The products then stay finite with their binomials and lengths.
const LIFT: f64 = f64::from_bits((1023 + 400) << 52);

/// The least of a coefficient's largest term, its weights lifted ([`LIFT`]), that is read: `2^-800`.
/// What underflow takes from the terms, under `2^-1000`, is then far below its rounding.
const LEAST: f64 = f64::from_bits((1023 - 800) << 52);

/// The Bernstein coefficients of a polynomial with the sign, on the Bezier piece `span` (positive
/// weights), of how its run across along `w` changes: `N'`, or `N' W - N W'` where a weight is not 1
/// (`N` the weighted runs across, `W` the weights).
///
/// With `g_i` the control points' runs across, `w_i` their weights and `n` the degree, the
/// coefficient `k` of the second, of degree `2 n - 2`, is
///
/// ```text
/// sum over i < j, i + j = k + 1 of (j - i) C(n, i) C(n, j) w_i w_j (g_j - g_i) / C(2 n - 2, k)
/// ```
///
/// Formed so, and not from the products of `N`, `W` and their slopes: those hold `w_i^2 g_i`, which
/// cancels, and beside which nothing is left of `w_i w_j` for weights far apart. The weights are
/// brought to one scale first, a power of two, so a factor of all of them changes nothing. `None`
/// where they lie so far apart that a coefficient would still be lost to underflow, for numbers too
/// large, or for a degree past the root finder's.
fn slope_across(span: &HomogeneousSpan<3>, w: Vec3) -> Option<Vec<f64>> {
    let degree = span.len().checked_sub(1)?;
    let across = |q: &[f64; 3]| Vec3::new(q[0], q[1], q[2]).dot(w);
    if span.iter().all(|(_, wt)| *wt == 1.0) {
        let run = span.iter().map(|(q, _)| across(q)).collect();
        let n = Bernstein2::new(degree, 0, run).ok()?;
        return Some(n.deriv_u().coefficients().to_vec());
    }
    if degree == 0 || 2 * degree > MAX_DEGREE {
        return None;
    }
    let weights: Vec<f64> = span.iter().map(|(_, wt)| *wt).collect();
    let weights = weights_near_one(&weights)?;
    // Each control point's place in the net, its run across, and its lifted weight.
    let points: Vec<(usize, f64, f64)> = span
        .iter()
        .zip(weights.iter())
        .enumerate()
        .map(|(i, ((q, wt), scaled))| (i, across(&q.map(|x| x / wt)), scaled * LIFT))
        .collect();
    // Each coefficient, and the size of its largest term: 0 where no term has a run across.
    let mut sums = vec![(0.0_f64, 0.0_f64); 2 * degree - 1];
    for &(i, from, a) in &points {
        for &(j, to, b) in points.iter().skip(i + 1) {
            let run = to - from;
            if run == 0.0 {
                continue;
            }
            let ways = binomial(degree, i) * binomial(degree, j) * (j - i) as f64;
            let term = a * b * run;
            let (sum, most) = sums.get_mut(i + j - 1)?;
            *sum += ways * term;
            // One lost altogether still counts.
            *most = most.max(term.abs()).max(f64::MIN_POSITIVE);
        }
    }
    let told = |(k, (sum, most)): (usize, &(f64, f64))| {
        let c = sum / binomial(2 * degree - 2, k);
        (c.is_finite() && (*most == 0.0 || *most >= LEAST)).then_some(c)
    };
    sums.iter().enumerate().map(told).collect()
}

/// How much of the resolution a flat curve may run back at a knot: `1e-4`. Where the whole of the
/// curve between a turn and the end of its span stays within this of that end ([`within`]), it is cut
/// at the end instead. Cut at the turn, a sliver would be left between the two that runs across by
/// no more than rounding, and the strips beside it would not meet. No point of a strip moves by
/// more than this for it, across the sweep or along it.
const RUN_BACK: f64 = 1e-4;

/// Turns nearer the end of a span than this part of it are found again from that end: `2^-20`.
const NEAR_END: f64 = 1.0 / (1_u64 << 20) as f64;

/// A place inside a Bezier span as its distances from the span's start and from its end, parts of
/// the span: the smaller one is exact to its own last digits, however small it is.
type Place = (f64, f64);

/// The roots inside the span of the polynomial with Bernstein coefficients `c`, in order; `None`
/// where they are not told apart.
fn turns(c: &[f64]) -> Option<Vec<Place>> {
    let found = bernstein_roots(c, 0.0, 1.0, RootLimits::DEFAULT);
    if !found.isolated {
        return None;
    }
    let mut places: Vec<Place> = found.places.iter().map(|s| (*s, 1.0 - s)).collect();
    if places.last().is_some_and(|p| p.1 < NEAR_END) {
        // Near 1 the numbers are too far apart to say how far from the end a root is.
        let back: Vec<f64> = c.iter().rev().copied().collect();
        let back = bernstein_roots(&back, 0.0, 1.0, RootLimits::DEFAULT);
        let mut ends = back.places.iter().copied();
        for p in places.iter_mut().rev().take_while(|p| p.1 < NEAR_END) {
            let end = ends.next()?;
            if (end - p.1).abs() > 8.0 * f64::EPSILON {
                return None;
            }
            p.1 = end;
        }
        // One seen from the end only.
        if !back.isolated || ends.next().is_some_and(|e| e < 0.5 * NEAR_END) {
            return None;
        }
    }
    places.retain(|p| p.0 > 0.0 && p.1 > 0.0);
    Some(places)
}

/// Whether the Bezier piece `span` (positive weights) lies within `reach` of `at`: its control
/// points do, so all of it does.
fn within(span: &HomogeneousSpan<3>, at: Option<&([f64; 3], f64)>, reach: f64) -> bool {
    let point = |(q, w): &([f64; 3], f64)| Point3::from(q.map(|x| x / w));
    at.map(point)
        .is_some_and(|at| span.iter().all(|c| point(c).distance(at) <= reach))
}

/// The Bezier piece `span` cut in two at the place `at` of it.
fn cut_in_two(span: &HomogeneousSpan<3>, at: Place) -> Option<[HomogeneousSpan<3>; 2]> {
    let row = |c: &([f64; 3], f64)| [c.0[0], c.0[1], c.0[2], c.1];
    let back = |half: Vec<[f64; 4]>| -> HomogeneousSpan<3> {
        half.iter().map(|&[x, y, z, w]| ([x, y, z], w)).collect()
    };
    if at.0 <= at.1 {
        let points: Vec<[f64; 4]> = span.iter().map(row).collect();
        let (first, last) = split(&points, at.0).ok()?;
        return Some([back(first), back(last)]);
    }
    // Counted from the nearer end.
    let points: Vec<[f64; 4]> = span.iter().rev().map(row).collect();
    let (mut last, mut first) = split(&points, at.1).ok()?;
    first.reverse();
    last.reverse();
    Some([back(first), back(last)])
}

/// The Bezier piece `span` cut at `turns`, its pieces added to `out`; not at one that only a
/// sliver within `reach` of an end of the span lies beyond. `None` where two turns are not apart.
fn cut_at_turns(
    span: HomogeneousSpan<3>,
    turns: &[Place],
    reach: f64,
    out: &mut Vec<HomogeneousSpan<3>>,
) -> Option<()> {
    let (mut rest, mut done, mut uncut) = (span, (0.0, 1.0), true);
    for &(from, to) in turns {
        // The place in what is left, each distance taken from the end it is exact at.
        let on = if from <= 0.5 {
            from - done.0
        } else {
            done.1 - to
        };
        let at = (on / done.1, to / done.1);
        if !(at.0 > 0.0 && at.1 > 0.0) {
            return None;
        }
        let [first, last] = cut_in_two(&rest, at)?;
        if within(&last, last.last(), reach) {
            break;
        }
        if uncut && within(&first, first.first(), reach) {
            continue;
        }
        out.push(first);
        (rest, done, uncut) = (last, (from, to), false);
    }
    out.push(rest);
    Some(())
}

/// A stretch of a flat curve that runs across the sweep one way: its start, its end and which way.
type OneWay = (f64, f64, bool);

/// The parts of the NURBS piece `net` (index `i`), flat in the plane of the sweep and the unit
/// `w`, on each of which it runs across the sweep one way, with that way ([`fold_strips`]); and
/// the curve they are parts of, `net` cut at its turns and on even knots ([`evenly_knotted`]). So
/// every part starts and ends at a knot, a whole number, and no turn is written as a parameter: a
/// turn between two knots of `net` a few floats apart, or none, has none near enough on `net`, and
/// one next to the end of a late span has none near enough on even knots either.
/// `res` is the document's resolution, which says how near a knot a turn is left uncut
/// ([`RUN_BACK`]).
/// Paid for: the net cut into its spans, each span's turns, each cut and each stretch between two.
fn net_parts<E: Halts>(
    net: &NurbsCurve<3>,
    w: Vec3,
    res: Resolution,
    i: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<(NurbsCurve<3>, Vec<OneWay>), E> {
    let unsupported = || SweepError::Unsupported(SweepUnsupported::Folds(i));
    let order = net.degree() as u64 + 1;
    pay(net_units(net).saturating_mul(order))?;
    let spans = bezier_spans(net).ok_or(SweepRefusal::NotFinite(i))?;
    let mut pieces: Vec<HomogeneousSpan<3>> = Vec::with_capacity(spans.len());
    for span in spans {
        // Its slope across, and its turns: looked for from its start, and where one is near its end
        // from there too.
        pay(order.saturating_mul(order).saturating_mul(3))?;
        let c = slope_across(&span, w).ok_or_else(unsupported)?;
        // A span running exactly along the sweep has no turn: its piece is left out below.
        let turns = if c.iter().any(|x| *x != 0.0) {
            turns(&c).ok_or_else(unsupported)?
        } else {
            Vec::new()
        };
        pay(order
            .saturating_mul(order)
            .saturating_mul(turns.len() as u64))?;
        cut_at_turns(span, &turns, RUN_BACK * res.zone().mm(), &mut pieces)
            .ok_or_else(unsupported)?;
    }
    let even = evenly_knotted(net, &pieces).ok_or(SweepRefusal::NotFinite(i))?;
    // The parts, each with its start, its end and which way it runs across.
    let mut parts: Vec<OneWay> = Vec::new();
    for k in 0..pieces.len() {
        let (from, to) = (k as f64, (k + 1) as f64);
        pay(order.saturating_mul(order))?;
        let (s, e) = (net_point(&even, from, i)?, net_point(&even, to, i)?);
        let across = (e - s).dot(w);
        if across.abs() <= 1e-9 * (1.0 + s.distance(e)) {
            continue;
        }
        let up = across > 0.0;
        match parts.last_mut() {
            Some((_, end, way)) if *way == up => *end = to,
            _ => parts.push((from, to, up)),
        }
    }
    Ok((even, parts))
}

/// The curve `net` as its Bezier pieces `spans`, in order from its start, each one unit long: on
/// the knots 0, 1, 2 and on, however near two knots of `net` are.
fn evenly_knotted(net: &NurbsCurve<3>, spans: &[HomogeneousSpan<3>]) -> Option<NurbsCurve<3>> {
    let degree = net.degree();
    let mut knots = vec![0.0; degree + 1];
    for k in 1..=spans.len() {
        knots.extend(std::iter::repeat_n(k as f64, degree));
    }
    knots.push(spans.len() as f64);
    // Each span starts at the point the one before ends at.
    let all = spans.iter().enumerate().flat_map(|(k, span)| {
        let shared = usize::from(k > 0);
        span.iter().skip(shared).copied()
    });
    let (points, weights): (Vec<[f64; 3]>, Vec<f64>) = all.unzip();
    let knots = KnotVector::new(degree, knots).ok()?;
    if net.weights().is_some() {
        NurbsCurve::from_homogeneous(knots, points, weights).ok()
    } else {
        NurbsCurve::new(knots, points, None).ok()
    }
}

/// The part of the curve `net` over `span`, on the same parameter; `net` is on even knots
/// ([`evenly_knotted`]) and `span` runs from one of them to another. `pay` is asked for that part.
fn even_part<E: Halts>(
    net: &NurbsCurve<3>,
    span: Extent1d,
    i: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<NurbsCurve<3>, E> {
    let degree = net.degree();
    let (from, to) = (span.min(), span.max());
    // Whole numbers no larger than the number of spans.
    let (first, last) = (from as usize * degree, to as usize * degree);
    let range = first..last + 1;
    pay((range.len() as u64).saturating_mul(degree as u64 + 1))?;
    let part = || {
        let mut knots = vec![from];
        for k in from as usize..=to as usize {
            knots.extend(std::iter::repeat_n(k as f64, degree));
        }
        knots.push(to);
        let knots = KnotVector::new(degree, knots).ok()?;
        let points = net.points().get(range.clone())?.to_vec();
        let weights = match net.weights() {
            Some(w) => Some(w.get(range)?.to_vec()),
            None => None,
        };
        NurbsCurve::new(knots, points, weights).ok()
    };
    Ok(part().ok_or(SweepRefusal::NotFinite(i))?)
}

/// The point of `net` (index `i` in the chain) at `t`.
fn net_point(net: &NurbsCurve<3>, t: f64, i: usize) -> Result<Point3, SweepError> {
    let q = net
        .point(t, Approach::Above)
        .map_err(|_| SweepRefusal::NotFinite(i))?;
    let q = Point3::from(q);
    if q.is_finite() {
        Ok(q)
    } else {
        Err(SweepRefusal::NotFinite(i).into())
    }
}

/// A turn and the rounding the pin allows past it.
const TURN: f64 = TAU + 1e-12;

/// The piece `p` (index `i`) extruded along `-dir` over the heights of `run`: those given, or for
/// a box `reach` heights that pass it, so
/// `S_u x S_v = G' x (-dir) = dir x G'`, the curve's left: `S(u, v) = G(u) - v dir` for `v` from
/// minus the highest to minus the lowest height along `dir` at which a point of the curve's
/// hull passes a corner of the box. A NURBS piece is one extrusion over its span. A circle's or
/// ellipse's extrusion runs over whole quarter arcs, at most a turn, in the quarter-arc
/// parameter (a turn over `[0, 1]`), so the span is covered by the quarter arcs holding it, a
/// turn at a time, each trimmed in `u` to the span's angles there and paid before it is made.
fn extruded<E: Halts>(
    p: &Piece,
    dir: Vec3,
    run: Run<'_>,
    i: usize,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
    out: &mut Vec<Strip>,
) -> Result<(), E> {
    let v = match run {
        // Moved by `h` along `dir`, the curve is at `v = -h`.
        Run::Between { below, above } => Extent1d::new(-above, below),
        Run::Past(reach) => {
            // The curve's points' heights along `dir` lie in `[lo, hi]`.
            let (lo, hi) = heights(&p.curve, dir).ok_or(SweepRefusal::NotFinite(i))?;
            let corners = reach.corners().map(|c| c.to_vec().dot(dir));
            let cmin = corners.iter().copied().fold(f64::INFINITY, f64::min);
            let cmax = corners.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            // Heights `h` the curve moves by: `cmin - hi ..= cmax - lo`.
            Extent1d::new(lo - cmax, hi - cmin)
        }
    }
    .ok_or(SweepRefusal::NotFinite(i))?;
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
        if let Curve::Nurbs(n) = &p.curve {
            pay(net_units(n))?;
        }
        out.push(whole(Swept {
            surface: build(p.span)?,
            u: Some(p.span),
            v: Some(v),
        }));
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
        pay(1)?;
        let next = (k + 4.0).min(k1);
        let range =
            Extent1d::new(k * FRAC_PI_2, next * FRAC_PI_2).ok_or(SweepRefusal::NotFinite(i))?;
        let (q0, q1) = (k / 4.0, next / 4.0);
        let u0 = arcs.parameter(a0.max(range.min())).clamp(q0, q1);
        let u1 = arcs.parameter(a1.min(range.max())).clamp(q0, q1);
        if let Some(u) = Extent1d::new(u0, u1).filter(|u| u.max() > u.min()) {
            out.push(whole(Swept {
                surface: build(range)?,
                u: Some(u),
                v: Some(v),
            }));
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
