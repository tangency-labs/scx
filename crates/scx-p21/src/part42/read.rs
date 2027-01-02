// Derived from solidcore `solidcore/crates/solidcore-record/src/step/read.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8 (its own origin: SolidCraft's `crates/step`,
// MIT OR Apache-2.0).
// Upstream record (verbatim from that file): STEP geometry entities (ISO 10303-42) to the plain
// data of [`super::geom`], from a parsed [`Exchange`] (ISO 10303-21) in one representation
// context's [`Units`].
// Changes: every refusal is a typed `P21Error` (was a `String`): `EntityCause::Missing`,
// `WrongType`, `BadParam` (with the parameter's position in its record) and `Invalid` (a typed
// `InvalidValue`), or `Unsupported::Entity` for valid input not read here; past a cap the input
// is beyond a limit, not refused (kind `Exhausted`): `Limit::TooDeep` for nesting, and
// `Limit::TooManyItems` (with the count and the cap) and `Limit::DegreeTooHigh` for more than
// `MAX_CTRL` control points or a degree above `MAX_DEGREE`, which the pin refused as bad data
// (`too_many` is new, and `degree` refuses only a degree below 1); so `entity`,
// `reference`, `num`, `logical`, `boolean`, `positive`, `knots`, `implied_knots`, `weights`,
// `degree`, `bspline_params`, `Reader::length`, `Reader::angle`, `Reader::point_in`,
// `Reader::point`, `Reader::ratios`, `Reader::direction`, `Reader::placement_in`,
// `Reader::placement`, `Reader::frame`, `Reader::axis1`, `Reader::vector_in`,
// `Reader::curve`, `Reader::curve_in`, `Reader::curve_2d`, `Reader::conic_scale`,
// `Reader::read_curve`, `Reader::trims`, `Reader::pcurve`, `Reader::pcurve_in`,
// `Reader::associated`, `Reader::bspline_curve`, `Reader::surface`, `Reader::surface_in`,
// `Reader::read_surface` and `Reader::bspline_surface` differ in their error paths alone.
// `Fields` (new, with `Fields::of`, `Fields::slot`, `Fields::get`, `Fields::bad`,
// `Fields::reference`, `Fields::opt_ref`, `Fields::num`, `Fields::list`, `Fields::logical`,
// `Fields::boolean`, `Fields::enumeration`) reads a record's parameters by the simple form's
// positions, so `bspline_params` no longer clones them; `number`, `logical_of`, `refuse`,
// `invalid`, `unsupported` and `Dim::count` are new. `Space` holds a `Dim` (was a `usize`),
// so `Space::model` and `Space::parameters` differ. `spec_of_type` uses `Instance::has` alone
// (it covers the simple name). A placement's entity name is checked before its location is
// read (was after; only which error comes first differs). 2D curves are cached at every
// level, the basis of a 2D trimmed curve too (was re-read each time); `Reader::curve_at`
// (new) is the one cached read. `Reader::new`, `Reader::units`, `Reader::factor`,
// `Reader::param_kinds`, `Reader::curve_param_kind`, `curve_form`, `surface_form` and
// `knot_spec` are the pin's. A refusal met through a curve, surface, pcurve, placement,
// axis or vector names it in `P21Error::Within` (the pin named only the innermost
// instance): `read_placement`, `read_axis1`, `read_vector` and `read_pcurve` (new) are the
// bodies of `placement_in`, `axis1`, `vector_in` and `pcurve_in`, which wrap them. An end knot
// written degree + 2 times is read without the control point it leaves unused (the pin's
// #30642, written anew in `super::end_knots`): `knots` and `implied_knots` give the points
// used too (`Knots`, new), and `Reader::unused_points` (new) says what was left out.
// `Reader::associated` names an item that does not read instead of refusing the curve, as the
// pin's topology reads an edge from the curve in space alone (`Builder::edge_geometry`);
// `Reader::unread_associated` (new) says which. A curve or surface that is itself at
// fault is remembered as one that reads is (`Kept`, new; the pin reads it again for each
// entity on it).
//! ISO 10303-42 geometry entities read into the plain data of [`super::geom`], from a parsed
//! [`Exchange`] in one representation context's [`Units`].
//!
//! Input is hostile: every count, number and reference is checked, nesting is capped
//! ([`MAX_GEOM_DEPTH`]), counts and degrees are capped ([`MAX_CTRL`], [`MAX_DEGREE`]) and
//! checked before anything is expanded, numbers must be finite and below [`MAX_COORD`] in size,
//! nothing is allocated ahead from a count in the file, shared entities are read once, and
//! every error is a typed [`P21Error`], never a panic. Data that is wrong is refused; input
//! past a cap is well formed but beyond a limit ([`P21Error::Exhausted`]: [`Limit::TooDeep`],
//! [`Limit::TooManyItems`], [`Limit::DegreeTooHigh`]).
//!
//! The only arithmetic is unit conversion: a length read times the length unit, an angle times
//! the plane angle unit, a coordinate in a parameter space times that parameter's unit, and the
//! knot counting of B-splines given without knots. Directions keep the ratios the file writes;
//! checks that would need a geometric quantity are the kernel's when it builds from this data.
//! The checks here are on the data alone: a direction that is exactly zero in every component,
//! a vector of magnitude zero, a radius, magnitude or weight of the wrong sign, a knot vector
//! that does not fit its control points.
//!
//! Where the file is outside ISO 10303-42 in a way that has one meaning, it is read: a
//! negative torus major radius (a spindle torus, which some writers emit), a negative cone
//! semi angle (its size is checked), an enumeration value the schema does not list (read as
//! the type's unspecified value), an end knot written once more than the degree + 1 times
//! allowed (the control point that leaves unused is left out, and
//! [`Reader::unused_points`] says so).
//!
//! A surface curve is its curve in space. An item of its associated geometry that does not read
//! (it is not in the file, or its surface or 2D curve is bad or of a kind not read here) is only
//! named, as [`Associated::Unread`] and in [`Reader::unread_associated`]: one bad surface does
//! not cost the faces beside it their edges.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::FRAC_PI_2;
use std::ops::Range;
use std::sync::Arc;

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};

use super::end_knots::{in_use, kept, kept_net, may_repeat};
use super::geom::{
    Associated, Axis1, BSplineCurve, BSplineSurface, Curve, CurveForm, KnotSpec, Logical, P3,
    Pcurve, Placement, PreferredRep, Surface, SurfaceCurveKind, SurfaceForm, Trim, TrimPreference,
    Vector,
};
use crate::error::{Counted, EntityCause, InvalidValue, Limit, P21Error, Refusal, Unsupported};
use crate::exchange::{Exchange, Instance, Param};
use crate::units::Units;

mod solid;
#[cfg(test)]
mod visit_tests;

/// A result whose error is a [`P21Error`].
type Result<T> = core::result::Result<T, P21Error>;

/// Geometry nesting followed (a trimmed curve of a surface curve of …). Every curve and
/// surface read checks it, so a reference cycle ends here. One read before counts with all that
/// is nested in it, so what a request gives is never nested deeper, whatever was read first.
pub const MAX_GEOM_DEPTH: usize = 12;
/// Most control points in one B-spline (the whole net for a surface).
pub const MAX_CTRL: usize = 1_000_000;
/// Largest coordinate or length, in file units (exclusive).
pub const MAX_COORD: f64 = 1e9;
/// Highest B-spline degree.
pub const MAX_DEGREE: usize = 32;
/// A cone's semi angle, in radians, must be smaller in size than this (π/2 less a margin for
/// the trigonometry near it). A zero semi-angle is the cylinder the same formula gives, so it
/// is read as written (the pin's `step/read.rs`, #33979).
const MAX_SEMI_ANGLE: f64 = FRAC_PI_2 - 1e-12;

/// What a number out of range is refused as needing.
const IN_RANGE: &str = "a finite number smaller than 1e9 in size";

/// How a parameter of a curve or surface scales from file units: angles by the angle unit,
/// lengths by the length unit, anything else (B-spline knots, ratios) not at all.
#[derive(Clone, Copy, Debug, PartialEq)]
enum ParamKind {
    Length,
    Angle,
    Plain,
}

/// The dimension of the space an entity is read in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Dim {
    /// A surface's parameter space, or a 2D placement in model space.
    Two,
    /// Model space.
    Three,
}

impl Dim {
    /// The most coordinates a point has.
    const fn count(self) -> usize {
        match self {
            Self::Two => 2,
            Self::Three => 3,
        }
    }
}

/// The space an entity is read in: the unit factors of its coordinates and of its direction
/// ratios, and its dimension.
#[derive(Clone, Copy, Debug)]
struct Space {
    /// Factor per coordinate of a point (and of a vector's components).
    pts: [f64; 3],
    /// Factor per direction ratio: 1 in model space, the parameter's unit in a parameter space.
    dirs: [f64; 3],
    /// Model space, or a parameter space (or 2D placement).
    dim: Dim,
}

impl Space {
    /// Model space in the length unit `l`.
    fn model(l: f64, dim: Dim) -> Self {
        Space {
            pts: [l, l, l],
            dirs: [1.0; 3],
            dim,
        }
    }

    /// A surface's parameter space whose parameters have the factors `s`.
    fn parameters(s: [f64; 3]) -> Self {
        Space {
            pts: s,
            dirs: s,
            dim: Dim::Two,
        }
    }
}

/// A curve by its number and, in the plane, the scales it is read in.
type CurveKey = (u64, Option<[u64; 2]>);

/// The key of curve `#id` in `sp`.
fn curve_key(id: u64, sp: Space) -> CurveKey {
    let [sx, sy, _] = sp.pts;
    let scales = (sp.dim == Dim::Two).then(|| [sx.to_bits(), sy.to_bits()]);
    (id, scales)
}

/// How many items of the lists of a curve or surface (control points, weights, knots and
/// multiplicities) are read for one unit of a budget ([`Reader::curve_paid`]).
pub const ITEMS_A_UNIT: usize = 64;

/// What ended a read that is paid for ([`Reader::curve_paid`]). It says nothing of the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Ended {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped(Stopped),
}

/// What a read is paid from, with the stop asked on the way; neither for a read that is not paid
/// for. Once it has ended, every later step ends too, and nothing met since is kept as known.
struct Work<'w> {
    by: Option<(&'w mut Budget, &'w Stop)>,
    /// The items paid for.
    items: usize,
    ended: Option<Ended>,
}

impl Work<'_> {
    /// Of a read that is not paid for.
    const fn free() -> Self {
        Work {
            by: None,
            items: 0,
            ended: None,
        }
    }

    /// The refusal of `#id` once the read has ended; its reader is told [`Self::ended`] instead.
    fn end<T>(&mut self, id: u64, why: Ended) -> Result<T> {
        self.ended = Some(why);
        refuse(id, EntityCause::Missing)
    }

    /// Charges `units` for `#id`, and looks at the stop.
    fn charge(&mut self, id: u64, units: usize) -> Result<()> {
        if let Some(why) = self.ended {
            return self.end(id, why);
        }
        let Some((budget, stop)) = &mut self.by else {
            return Ok(());
        };
        if let Err(e) = stop.check() {
            return self.end(id, Ended::Stopped(e));
        }
        match budget.charge(units as u64) {
            Ok(()) => Ok(()),
            Err(e) => self.end(id, Ended::Exhausted(e)),
        }
    }

    /// Charges `more` items of the lists of `#id`, before the first of them is read.
    fn pay(&mut self, id: u64, more: usize) -> Result<()> {
        let all = self.items.saturating_add(more);
        let units = all.div_ceil(ITEMS_A_UNIT) - self.items.div_ceil(ITEMS_A_UNIT);
        self.items = all;
        self.charge(id, units)
    }

    /// Looks at the stop at every [`ITEMS_A_UNIT`]-th item of a list of `#id`, `k` its place.
    fn poll(&mut self, id: u64, k: usize) -> Result<()> {
        if k % ITEMS_A_UNIT == ITEMS_A_UNIT - 1 {
            self.charge(id, 0)?;
        }
        Ok(())
    }
}

/// Reads geometry from one exchange structure, in one context's units.
pub struct Reader<'a> {
    ex: &'a Exchange,
    units: Units,
    /// The curves: in space by number alone, in the plane with the scales they are read in too.
    curves: Kept<CurveKey, Curve>,
    surfaces: Kept<u64, Surface>,
    unused_points: BTreeMap<u64, usize>,
    /// The items of associated geometry that do not read where they were met.
    unread: BTreeSet<u64>,
    /// The deepest level the read under way has come to.
    deepest: usize,
    /// Whether the read under way lost an item to the nesting limit, so that its result is of its
    /// depth.
    cut: bool,
    /// Whether any read so far met the nesting limit.
    met_limit: bool,
    /// Whether the last failure is not of the entity being read: it is of one nested in it, or of
    /// its depth.
    below: bool,
    /// How many points were read, each time counted.
    #[cfg(test)]
    points_read: std::sync::atomic::AtomicUsize,
}

/// The curves or the surfaces read.
struct Kept<K, T> {
    /// What is the same wherever it is read from, with the levels nested in it: a result, or a
    /// failure of the entity itself, so that a large list with a fault at its end is walked once
    /// for each depth at most, and once where nothing is nested in it. A failure of what is nested
    /// in it is not here. What is nested is read before
    /// the rest of an entity, so reading it again goes down to the one at fault in no more steps
    /// than the nesting limit allows, and tells of the depth and the way there as they are from
    /// where it is read. A failure here holds no text out of the file ([`bare`]).
    whole: BTreeMap<K, (Result<Arc<T>>, usize)>,
    /// The results that lost an item to the nesting limit, each for the depth it was read at.
    partial: BTreeMap<(K, usize), Arc<T>>,
}

/// What is known of a curve or surface.
struct Known<T> {
    got: Result<Arc<T>>,
    /// The levels nested in it.
    levels: usize,
    /// Whether it lost an item to the nesting limit.
    cut: bool,
}

impl<K: Ord + Copy, T> Kept<K, T> {
    const fn new() -> Self {
        Kept {
            whole: BTreeMap::new(),
            partial: BTreeMap::new(),
        }
    }

    /// What is known of `key` for `depth`, the same as reading it there gives. One that would be
    /// nested past the limit there with what is in it is not known: it is read as far as the limit
    /// goes.
    fn get(&self, key: &K, depth: usize) -> Option<Known<T>> {
        if let Some((got, levels)) = self.whole.get(key)
            && depth + levels <= MAX_GEOM_DEPTH
        {
            return Some(Known {
                got: got.clone(),
                levels: *levels,
                cut: false,
            });
        }
        let got = self.partial.get(&(*key, depth))?;
        Some(Known {
            got: Ok(got.clone()),
            levels: MAX_GEOM_DEPTH.saturating_sub(depth),
            cut: true,
        })
    }
}

/// The text out of the file in the cause of `e`, the name of the entity it is of.
fn name_in(e: &mut P21Error) -> Option<(u64, &mut String)> {
    match e {
        P21Error::Within { source, .. } => name_in(source),
        P21Error::Refused(Refusal::Entity {
            id,
            cause: EntityCause::WrongType { found: name, .. },
        })
        | P21Error::Unsupported(Unsupported::Entity { id, name }) => Some((*id, name)),
        _ => None,
    }
}

/// `e` without the name of the entity at fault, where that is the file's: the file has it, and a
/// long one is not copied for each entity that uses this one. [`Reader::named`] gives it back.
fn bare(ex: &Exchange, mut e: P21Error) -> P21Error {
    if let Some((id, name)) = name_in(&mut e)
        && ex.get(id).is_some_and(|x| x.name() == name)
    {
        *name = String::new();
    }
    e
}

/// The splines this module has no form for, unless one is given ([`Reader::give_curve`]).
const LOCALLY_REFINED: [&str; 4] = [
    "LOCALLY_REFINED_SPLINE_CURVE",
    "LOCALLY_REFINED_SPLINE_SURFACE",
    "RATIONAL_LOCALLY_REFINED_SPLINE_CURVE",
    "RATIONAL_LOCALLY_REFINED_SPLINE_SURFACE",
];

/// The one curve or surface (entity id) that the curve or surface `e` is trimmed from, offset from, a
/// copy of or swept by. `None` for any other.
#[must_use]
pub fn made_from(e: &Instance) -> Option<u64> {
    // All of them name it first, after their own name.
    match e.name() {
        "BOUNDED_SURFACE_CURVE"
        | "CURVE_REPLICA"
        | "INTERSECTION_CURVE"
        | "OFFSET_CURVE_3D"
        | "OFFSET_SURFACE"
        | "RECTANGULAR_TRIMMED_SURFACE"
        | "SEAM_CURVE"
        | "SURFACE_CURVE"
        | "SURFACE_OF_LINEAR_EXTRUSION"
        | "SURFACE_OF_REVOLUTION"
        | "SURFACE_REPLICA"
        | "TRIMMED_CURVE"
            if !e.is_complex() =>
        {
            e.params().get(1)?.as_ref_id()
        }
        _ => None,
    }
}

/// `#id` is not `expected`. What it is, [`Reader::named`] says.
fn wrong_type<T>(id: u64, expected: &'static str) -> Result<T> {
    let found = String::new();
    refuse(id, EntityCause::WrongType { expected, found })
}

/// `cause`, at `#id`.
fn refuse<T>(id: u64, cause: EntityCause) -> Result<T> {
    Err(P21Error::entity(id, cause))
}

/// An inconsistent or out-of-range value at `#id`.
fn invalid<T>(id: u64, what: InvalidValue) -> Result<T> {
    refuse(id, EntityCause::Invalid(what))
}

/// Valid input this reader has no mapping for: `#id`, an instance called `name`.
fn unsupported(id: u64, name: &str) -> P21Error {
    P21Error::Unsupported(Unsupported::Entity {
        id,
        name: name.to_owned(),
    })
}

fn entity(ex: &Exchange, id: u64) -> Result<&Instance> {
    ex.get(id)
        .ok_or_else(|| P21Error::entity(id, EntityCause::Missing))
}

/// A number below [`MAX_COORD`] in size, parameter `index` of `#id` (or an item of it).
fn number(id: u64, index: usize, p: Option<&Param>) -> Result<f64> {
    let Some(x) = p.and_then(Param::as_f64) else {
        return refuse(
            id,
            EntityCause::BadParam {
                index,
                expected: "a number",
            },
        );
    };
    if x.is_finite() && x.abs() < MAX_COORD {
        Ok(x)
    } else {
        refuse(
            id,
            EntityCause::BadParam {
                index,
                expected: IN_RANGE,
            },
        )
    }
}

/// `x`, parameter `index` of `#id`, times a unit `factor`: refused when the product overflows,
/// as a number out of range (a finite coordinate in a huge conversion-based unit is no model
/// size; the pin refuses it too since #23901).
fn scaled(id: u64, index: usize, x: f64, factor: f64) -> Result<f64> {
    let y = x * factor;
    if y.is_finite() {
        Ok(y)
    } else {
        refuse(
            id,
            EntityCause::BadParam {
                index,
                expected: IN_RANGE,
            },
        )
    }
}

/// A LOGICAL, if `p` is one.
fn logical_of(p: Option<&Param>) -> Option<Logical> {
    match p.and_then(Param::as_enum) {
        Some("T") => Some(Logical::True),
        Some("F") => Some(Logical::False),
        Some("U") => Some(Logical::Unknown),
        _ => None,
    }
}

/// The parameters of one record, read by the positions of the entity's simple form: position
/// `i` is `params[i + add - sub]`, and a refusal names that record position.
#[derive(Clone, Copy)]
struct Fields<'a> {
    id: u64,
    params: &'a [Param],
    add: usize,
    sub: usize,
}

impl<'a> Fields<'a> {
    /// The parameters of `e` (`#id`), as they stand.
    fn of(id: u64, e: &'a Instance) -> Self {
        Fields {
            id,
            params: e.params(),
            add: 0,
            sub: 0,
        }
    }

    /// The record position of simple-form position `i`.
    fn slot(self, i: usize) -> Option<usize> {
        (i + self.add).checked_sub(self.sub)
    }

    fn get(self, i: usize) -> Option<&'a Param> {
        self.params.get(self.slot(i)?)
    }

    /// Simple-form position `i` is not `expected`.
    fn bad(self, i: usize, expected: &'static str) -> P21Error {
        P21Error::entity(
            self.id,
            EntityCause::BadParam {
                index: self.slot(i).unwrap_or(0),
                expected,
            },
        )
    }

    fn reference(self, i: usize) -> Result<u64> {
        self.opt_ref(i)
            .ok_or_else(|| self.bad(i, "an entity reference"))
    }

    fn opt_ref(self, i: usize) -> Option<u64> {
        self.get(i).and_then(Param::as_ref_id)
    }

    fn num(self, i: usize) -> Result<f64> {
        number(self.id, self.slot(i).unwrap_or(0), self.get(i))
    }

    /// Parameter `i` times a unit `factor`, refused when the product overflows.
    fn scaled(self, i: usize, factor: f64) -> Result<f64> {
        scaled(self.id, self.slot(i).unwrap_or(0), self.num(i)?, factor)
    }

    fn list(self, i: usize, expected: &'static str) -> Result<&'a [Param]> {
        self.get(i)
            .and_then(Param::as_list)
            .ok_or_else(|| self.bad(i, expected))
    }

    /// How many items the list attribute `i` has; none where it is no list.
    fn items(self, i: usize) -> usize {
        self.get(i).and_then(Param::as_list).map_or(0, <[_]>::len)
    }

    fn logical(self, i: usize) -> Result<Logical> {
        logical_of(self.get(i)).ok_or_else(|| self.bad(i, "a logical"))
    }

    fn boolean(self, i: usize) -> Result<bool> {
        self.get(i)
            .and_then(Param::as_bool)
            .ok_or_else(|| self.bad(i, "a boolean"))
    }

    fn enumeration(self, i: usize) -> Option<&'a str> {
        self.get(i).and_then(Param::as_enum)
    }
}

/// `x` when it is positive; else the refusal `what` at `#id`.
fn positive(id: u64, x: f64, what: InvalidValue) -> Result<f64> {
    if x > 0.0 { Ok(x) } else { invalid(id, what) }
}

fn curve_form(p: Option<&Param>) -> CurveForm {
    match p.and_then(Param::as_enum) {
        Some("POLYLINE_FORM") => CurveForm::PolylineForm,
        Some("CIRCULAR_ARC") => CurveForm::CircularArc,
        Some("ELLIPTIC_ARC") => CurveForm::EllipticArc,
        Some("PARABOLIC_ARC") => CurveForm::ParabolicArc,
        Some("HYPERBOLIC_ARC") => CurveForm::HyperbolicArc,
        _ => CurveForm::Unspecified,
    }
}

fn surface_form(p: Option<&Param>) -> SurfaceForm {
    match p.and_then(Param::as_enum) {
        Some("PLANE_SURF") => SurfaceForm::PlaneSurf,
        Some("CYLINDRICAL_SURF") => SurfaceForm::CylindricalSurf,
        Some("CONICAL_SURF") => SurfaceForm::ConicalSurf,
        Some("SPHERICAL_SURF") => SurfaceForm::SphericalSurf,
        Some("TOROIDAL_SURF") => SurfaceForm::ToroidalSurf,
        Some("SURF_OF_REVOLUTION") => SurfaceForm::SurfOfRevolution,
        Some("RULED_SURF") => SurfaceForm::RuledSurf,
        Some("GENERALISED_CONE") => SurfaceForm::GeneralisedCone,
        Some("QUADRIC_SURF") => SurfaceForm::QuadricSurf,
        Some("SURF_OF_LINEAR_EXTRUSION") => SurfaceForm::SurfOfLinearExtrusion,
        _ => SurfaceForm::Unspecified,
    }
}

fn knot_spec(p: Option<&Param>) -> KnotSpec {
    match p.and_then(Param::as_enum) {
        Some("UNIFORM_KNOTS") => KnotSpec::UniformKnots,
        Some("QUASI_UNIFORM_KNOTS") => KnotSpec::QuasiUniformKnots,
        Some("PIECEWISE_BEZIER_KNOTS") => KnotSpec::PiecewiseBezierKnots,
        _ => KnotSpec::Unspecified,
    }
}

/// What a B-spline's multiplicities have to be (one more at an end is read, see [`in_use`]).
const MULTIPLICITIES: &str = "knot multiplicities from 1 to the degree + 1";

/// Distinct knots, multiplicities and the control points they use.
type Knots = (Vec<f64>, Vec<usize>, Range<usize>);

/// Distinct knots and multiplicities from positions `mi` and `ki` of `f`, checked against
/// `n_ctrl` points of `degree` before anything is expanded (a file can claim multiplicities
/// that would need gigabytes), and which of those points they use: all but the outermost one
/// at an end whose knot is written degree + 2 times ([`in_use`]).
fn knots(
    f: Fields<'_>,
    mi: usize,
    ki: usize,
    n_ctrl: usize,
    degree: usize,
    work: &mut Work<'_>,
) -> Result<Knots> {
    let listed = f.list(mi, "a list of knot multiplicities")?;
    let values = f.list(ki, "a list of knots")?;
    // Every multiplicity is at least 1, so no valid list is longer than the knot count: a
    // longer one is refused before either list is converted (the pin's #32070).
    let most = n_ctrl.saturating_add(degree).saturating_add(1);
    if listed.len() > most || values.len() > most {
        return invalid(f.id, InvalidValue::KnotCount);
    }
    let m: Vec<usize> = listed
        .iter()
        .enumerate()
        .map(|(i, x)| {
            work.poll(f.id, i)?;
            // Narrowed only after the range check: `as usize` wraps a huge count to a small
            // one on a 32-bit target (the pin's #32070).
            x.as_i64()
                .and_then(|v| usize::try_from(v).ok())
                .filter(|v| may_repeat(*v, i, listed.len(), degree))
                .ok_or_else(|| f.bad(mi, MULTIPLICITIES))
        })
        .collect::<Result<_>>()?;
    let too_many = |m: &[usize]| m.iter().any(|v| *v > degree + 1);
    // One more than degree + 1 at an end has a meaning only in knots that are right otherwise.
    let refused = if too_many(&m) {
        |f: Fields<'_>, mi, _| Err(f.bad(mi, MULTIPLICITIES))
    } else {
        |f: Fields<'_>, _, cause| invalid(f.id, cause)
    };
    let at = f.slot(ki).unwrap_or(0);
    let raw: Vec<f64> = values
        .iter()
        .enumerate()
        .map(|(i, x)| {
            work.poll(f.id, i)?;
            number(f.id, at, Some(x))
        })
        .collect::<Result<_>>()?;
    if m.len() != raw.len() || raw.windows(2).any(|w| w.first() > w.get(1)) {
        return refused(f, mi, InvalidValue::KnotsDecrease);
    }
    // Some writers list a knot twice; that is one knot with both multiplicities.
    let (mut k, mut mm): (Vec<f64>, Vec<usize>) = (Vec::new(), Vec::new());
    for (x, n) in raw.into_iter().zip(m) {
        match (k.last(), mm.last_mut()) {
            (Some(last), Some(lm)) if *last == x => *lm += n,
            _ => {
                k.push(x);
                mm.push(n);
            }
        }
    }
    let mut m = mm;
    let allowed = |(i, v): (usize, &usize)| may_repeat(*v, i, m.len(), degree);
    let fits = m.iter().try_fold(0usize, |a, v| a.checked_add(*v)) == Some(n_ctrl + degree + 1);
    if k.len() < 2 || !m.iter().enumerate().all(allowed) || (!fits && too_many(&m)) {
        return refused(f, mi, InvalidValue::KnotVector);
    }
    if !fits {
        return refused(f, mi, InvalidValue::KnotCount);
    }
    let used = in_use(&mut m, n_ctrl, degree);
    // What is left without an unused point has to be a spline still: more points than its degree.
    if used.len() < n_ctrl && used.len() <= degree {
        return refused(f, mi, InvalidValue::KnotVector);
    }
    Ok((k, m, used))
}

/// Knots of a B-spline given by its type alone (`BEZIER_`, `UNIFORM_`, `QUASI_UNIFORM_CURVE`
/// and their surfaces), `#id`: the knot values are whole numbers and the multiplicities
/// counts, laid out from the number of control points and the degree (integer arithmetic
/// only), as ISO 10303-42 defines each knot type. They use every control point.
fn implied_knots(id: u64, spec: KnotSpec, n_ctrl: usize, degree: usize) -> Result<Knots> {
    if n_ctrl <= degree {
        return invalid(id, InvalidValue::TooFewControlPoints);
    }
    let all = 0..n_ctrl;
    match spec {
        KnotSpec::PiecewiseBezierKnots => {
            // Segments of `degree`, full interior multiplicity.
            let segs = (n_ctrl - 1) / degree;
            if segs * degree + 1 != n_ctrl {
                return invalid(id, InvalidValue::BezierSegments);
            }
            let k = (0..=segs).map(|s| s as f64).collect();
            let mut m = vec![degree; segs + 1];
            if let Some(f) = m.first_mut() {
                *f = degree + 1;
            }
            if let Some(l) = m.last_mut() {
                *l = degree + 1;
            }
            Ok((k, m, all))
        }
        KnotSpec::UniformKnots => {
            let n = n_ctrl + degree + 1;
            // n ≤ MAX_CTRL + MAX_DEGREE + 1, so the counts fit in i64 and convert exactly.
            let k = (0..n).map(|i| (i as i64 - degree as i64) as f64).collect();
            Ok((k, vec![1; n], all))
        }
        KnotSpec::QuasiUniformKnots | KnotSpec::Unspecified => {
            // Quasi-uniform: clamped ends, uniform interior.
            let inner = n_ctrl - degree;
            let k = (0..=inner).map(|i| i as f64).collect();
            let mut m = vec![1; inner + 1];
            if let Some(f) = m.first_mut() {
                *f = degree + 1;
            }
            if let Some(l) = m.last_mut() {
                *l = degree + 1;
            }
            Ok((k, m, all))
        }
    }
}

/// `n` positive weights: the list `p`, parameter `index` of `#id`.
fn weights(
    id: u64,
    index: usize,
    p: Option<&Param>,
    n: usize,
    work: &mut Work<'_>,
) -> Result<Vec<f64>> {
    let Some(list) = p.and_then(Param::as_list) else {
        return refuse(
            id,
            EntityCause::BadParam {
                index,
                expected: "a list of weights",
            },
        );
    };
    let w: Vec<f64> = list
        .iter()
        .enumerate()
        .map(|(k, w)| {
            work.poll(id, k)?;
            number(id, index, Some(w)).and_then(|w| {
                if w > 0.0 {
                    Ok(w)
                } else {
                    invalid(id, InvalidValue::WeightNotPositive)
                }
            })
        })
        .collect::<Result<_>>()?;
    if w.len() == n {
        Ok(w)
    } else {
        invalid(id, InvalidValue::WeightCount)
    }
}

/// A list of `count` items of kind `what` in `#id`: [`Limit::TooManyItems`] past [`MAX_CTRL`].
fn too_many(id: u64, what: Counted, count: usize) -> Result<()> {
    if count > MAX_CTRL {
        return Err(Limit::TooManyItems {
            id,
            what,
            count,
            limit: MAX_CTRL,
        }
        .into());
    }
    Ok(())
}

fn degree(f: Fields<'_>, i: usize) -> Result<usize> {
    f.get(i)
        .and_then(Param::as_i64)
        .filter(|d| *d >= 1)
        .ok_or_else(|| f.bad(i, "a degree from 1 to 32"))
        .and_then(|d| {
            // A degree beyond the cap is a size limit; one below 1 is not a degree.
            usize::try_from(d)
                .ok()
                .filter(|d| *d <= MAX_DEGREE)
                .ok_or_else(|| {
                    Limit::DegreeTooHigh {
                        id: f.id,
                        degree: d,
                        limit: MAX_DEGREE,
                    }
                    .into()
                })
        })
}

/// The knot type a B-spline entity's (sub)type implies when it lists no knots.
fn spec_of_type(e: &Instance) -> KnotSpec {
    if e.has("BEZIER_CURVE") || e.has("BEZIER_SURFACE") {
        KnotSpec::PiecewiseBezierKnots
    } else if e.has("UNIFORM_CURVE") || e.has("UNIFORM_SURFACE") {
        KnotSpec::UniformKnots
    } else {
        KnotSpec::QuasiUniformKnots
    }
}

/// The parameters of a simple or complex B-spline entity `#id`, at the simple form's
/// positions: the name first, then the `B_SPLINE_*` attributes; then, from 0, the
/// `*_WITH_KNOTS` ones when it has them.
fn bspline_params<'a>(
    id: u64,
    e: &'a Instance,
    base: &str,
    with_knots: &str,
) -> Result<(Fields<'a>, Option<Fields<'a>>)> {
    if e.is_complex() {
        let b = e.record(base).ok_or_else(|| unsupported(id, ""))?;
        let b = Fields {
            id,
            params: b,
            add: 0,
            sub: 1,
        };
        let k = e.record(with_knots).map(|k| Fields {
            id,
            params: k,
            add: 0,
            sub: 0,
        });
        Ok((b, k))
    } else {
        let b = Fields::of(id, e);
        let n = if base == "B_SPLINE_CURVE" { 6 } else { 8 };
        let k = (e.name() == with_knots).then_some(Fields { add: n, ..b });
        Ok((b, k))
    }
}

impl<'a> Reader<'a> {
    /// A reader of `ex` whose lengths and angles are in `units`.
    pub fn new(ex: &'a Exchange, units: Units) -> Self {
        Reader {
            ex,
            units,
            curves: Kept::new(),
            surfaces: Kept::new(),
            unused_points: BTreeMap::new(),
            unread: BTreeSet::new(),
            deepest: 0,
            cut: false,
            met_limit: false,
            below: false,
            #[cfg(test)]
            points_read: std::sync::atomic::AtomicUsize::new(0),
        }
    }

    /// The B-splines read so far (entity ids) that list control points nothing uses, each with
    /// how many it left out: the outermost point (a surface's outermost row) at an end whose
    /// knot has the multiplicity degree + 2, one more than ISO 10303-42 allows. The curve or
    /// surface is the same without them.
    pub fn unused_points(&self) -> &BTreeMap<u64, usize> {
        &self.unused_points
    }

    /// Whether anything read so far was nested past [`MAX_GEOM_DEPTH`]: something asked for, which is
    /// refused then, or an associated item, which its curve stands without.
    #[must_use]
    pub const fn met_nesting_limit(&self) -> bool {
        self.met_limit
    }

    /// The items of associated geometry (entity ids) of the curves read so far that do not read,
    /// each a pcurve or a surface: the curves in space stand without them. A surface curve is
    /// here by its own number where its list of them does not read. One nested too deep under one
    /// of those curves is here too, also where it reads from less deep. One on a surface that is a
    /// locally refined spline, or is made from one, is not here: this module has no form for it, and
    /// nothing is known to be wrong with it.
    pub fn unread_associated(&self) -> BTreeSet<u64> {
        self.unread.clone()
    }

    /// `got`, with the name of the entity at fault, which is not held inside the reader.
    fn named<T>(&self, got: Result<T>) -> Result<T> {
        got.map_err(|mut e| {
            if let Some((id, name)) = name_in(&mut e)
                && name.is_empty()
                && let Some(x) = self.ex.get(id)
            {
                x.name().clone_into(name);
            }
            e
        })
    }

    /// The units the reader converts from.
    pub fn units(&self) -> Units {
        self.units
    }

    fn length(&self, f: Fields<'_>, i: usize) -> Result<f64> {
        scaled(f.id, f.slot(i).unwrap_or(0), f.num(i)?, self.units.len)
    }

    fn angle(&self, f: Fields<'_>, i: usize) -> Result<f64> {
        scaled(f.id, f.slot(i).unwrap_or(0), f.num(i)?, self.units.ang)
    }

    /// A `CARTESIAN_POINT`, each coordinate times its factor in `sp`.
    fn point_in(&self, id: u64, sp: Space) -> Result<P3> {
        #[cfg(test)]
        self.points_read
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let e = entity(self.ex, id)?;
        if e.name() != "CARTESIAN_POINT" {
            return wrong_type(id, "CARTESIAN_POINT");
        }
        let f = Fields::of(id, e);
        let c = f.list(1, "a list of coordinates")?;
        if c.is_empty() || c.len() > sp.dim.count() {
            return Err(f.bad(
                1,
                match sp.dim {
                    Dim::Two => "one or two coordinates",
                    Dim::Three => "one to three coordinates",
                },
            ));
        }
        let g = |i: usize| -> Result<f64> {
            if i < c.len() {
                number(id, 1, c.get(i))
            } else {
                Ok(0.0)
            }
        };
        let [sx, sy, sz] = sp.pts;
        Ok([
            scaled(id, 1, g(0)?, sx)?,
            scaled(id, 1, g(1)?, sy)?,
            if sp.dim == Dim::Three {
                scaled(id, 1, g(2)?, sz)?
            } else {
                0.0
            },
        ])
    }

    /// A `CARTESIAN_POINT` in millimetres.
    pub fn point(&self, id: u64) -> Result<P3> {
        self.named(self.point_in(id, self.space()))
    }

    /// A `CARTESIAN_POINT` of a drawing in the plane, of one or two coordinates: in millimetres,
    /// at z = 0.
    ///
    /// # Errors
    /// The point's fault.
    pub fn plane_point(&self, id: u64) -> Result<P3> {
        self.named(self.point_in(id, Space::model(self.units.len, Dim::Two)))
    }

    /// The curve `#id` of a drawing in the plane, its points and placements of two coordinates:
    /// in millimetres, at z = 0. A reader that reads one so should read no `PCURVE`.
    ///
    /// # Errors
    /// The curve's fault.
    pub fn plane_curve(&mut self, id: u64) -> Result<Arc<Curve>> {
        let sp = Space::model(self.units.len, Dim::Two);
        let got = self.curve_at(id, sp, 0, &mut Work::free());
        self.named(got)
    }

    /// The ratios of a `DIRECTION`, each times `s`. Refused when every ratio is exactly zero:
    /// that needs no arithmetic. A direction too short to normalise is the kernel's to refuse.
    fn ratios(&self, id: u64, s: [f64; 3], dim: Dim) -> Result<P3> {
        let e = entity(self.ex, id)?;
        if e.name() != "DIRECTION" {
            return wrong_type(id, "DIRECTION");
        }
        let f = Fields::of(id, e);
        let c = f.list(1, "a list of direction ratios")?;
        if c.is_empty() || c.len() > dim.count() {
            return Err(f.bad(
                1,
                match dim {
                    Dim::Two => "one or two direction ratios",
                    Dim::Three => "one to three direction ratios",
                },
            ));
        }
        let g = |i: usize| -> Result<f64> {
            if i < c.len() {
                number(id, 1, c.get(i))
            } else {
                Ok(0.0)
            }
        };
        let [sx, sy, sz] = s;
        let d = [
            scaled(id, 1, g(0)?, sx)?,
            scaled(id, 1, g(1)?, sy)?,
            if dim == Dim::Three {
                scaled(id, 1, g(2)?, sz)?
            } else {
                0.0
            },
        ];
        if d == [0.0; 3] {
            return invalid(id, InvalidValue::ZeroDirection);
        }
        Ok(d)
    }

    /// A `DIRECTION` in model space: its ratios as written (not normalised).
    pub fn direction(&self, id: u64) -> Result<P3> {
        self.named(self.direction_in(id))
    }

    fn direction_in(&self, id: u64) -> Result<P3> {
        self.ratios(id, [1.0; 3], Dim::Three)
    }

    /// Model space, in millimetres.
    fn space(&self) -> Space {
        Space::model(self.units.len, Dim::Three)
    }

    /// `AXIS2_PLACEMENT_3D` in 3D, or `AXIS2_PLACEMENT_2D` (no axis) in 2D.
    fn placement_in(&self, id: u64, sp: Space) -> Result<Placement> {
        self.read_placement(id, sp).map_err(|e| e.within(id))
    }

    fn read_placement(&self, id: u64, sp: Space) -> Result<Placement> {
        let e = entity(self.ex, id)?;
        let expected = match sp.dim {
            Dim::Three => "AXIS2_PLACEMENT_3D",
            Dim::Two => "AXIS2_PLACEMENT_2D",
        };
        if e.name() != expected {
            return wrong_type(id, expected);
        }
        let f = Fields::of(id, e);
        let origin = self.point_in(f.reference(1)?, sp)?;
        let (axis, rf) = match sp.dim {
            Dim::Three => {
                let z = match f.opt_ref(2) {
                    Some(d) => Some(self.ratios(d, sp.dirs, sp.dim)?),
                    None => None,
                };
                (z, f.opt_ref(3))
            }
            Dim::Two => (None, f.opt_ref(2)),
        };
        let ref_direction = match rf {
            Some(d) => Some(self.ratios(d, sp.dirs, sp.dim)?),
            None => None,
        };
        Ok(Placement {
            origin,
            axis,
            ref_direction,
        })
    }

    /// An `AXIS2_PLACEMENT_3D` in millimetres.
    pub fn placement(&self, id: u64) -> Result<Placement> {
        self.named(self.placement_in(id, self.space()))
    }

    /// A placement in 3D space (an assembly's or a mapped item's): `AXIS2_PLACEMENT_3D`, or an
    /// `AXIS2_PLACEMENT_2D` as the placement in the XY plane it describes.
    pub fn frame(&self, id: u64) -> Result<Placement> {
        let dim = if entity(self.ex, id)?.name() == "AXIS2_PLACEMENT_2D" {
            Dim::Two
        } else {
            Dim::Three
        };
        self.named(self.placement_in(id, Space::model(self.units.len, dim)))
    }

    /// An `AXIS1_PLACEMENT` in millimetres.
    pub fn axis1(&self, id: u64) -> Result<Axis1> {
        self.named(self.axis1_in(id))
    }

    fn axis1_in(&self, id: u64) -> Result<Axis1> {
        self.read_axis1(id).map_err(|e| e.within(id))
    }

    fn read_axis1(&self, id: u64) -> Result<Axis1> {
        let e = entity(self.ex, id)?;
        if e.name() != "AXIS1_PLACEMENT" {
            return wrong_type(id, "AXIS1_PLACEMENT");
        }
        let f = Fields::of(id, e);
        let origin = self.point_in(f.reference(1)?, self.space())?;
        let direction = match f.opt_ref(2) {
            Some(d) => Some(self.direction_in(d)?),
            None => None,
        };
        Ok(Axis1 { origin, direction })
    }

    /// A `VECTOR`: its orientation's ratios and its magnitude as written, with the factors of
    /// `sp`. Refused when the magnitude is negative or zero.
    fn vector_in(&self, id: u64, sp: Space) -> Result<Vector> {
        self.read_vector(id, sp).map_err(|e| e.within(id))
    }

    fn read_vector(&self, id: u64, sp: Space) -> Result<Vector> {
        let e = entity(self.ex, id)?;
        if e.name() != "VECTOR" {
            return wrong_type(id, "VECTOR");
        }
        let f = Fields::of(id, e);
        let orientation = self.ratios(f.reference(1)?, [1.0; 3], sp.dim)?;
        let magnitude = f.num(2)?;
        if magnitude < 0.0 {
            return invalid(id, InvalidValue::NegativeMagnitude);
        }
        if magnitude == 0.0 {
            return invalid(id, InvalidValue::ZeroMagnitude);
        }
        Ok(Vector {
            orientation,
            magnitude,
            scale: sp.pts,
        })
    }

    /// A 3D curve entity.
    pub fn curve(&mut self, id: u64) -> Result<Arc<Curve>> {
        let got = self.curve_in(id, 0, &mut Work::free());
        self.named(got)
    }

    /// [`Self::curve`], paid for: a unit for each curve and surface that is read on the way (also
    /// those a surface curve lists beside its curve in space), and one for every
    /// [`ITEMS_A_UNIT`] items of their lists. Each is charged by the length of the list as it is
    /// written, before its first item is read, whether or not they turn out to be right. `stop` is
    /// asked first, before each of them and on the way through. What was read before costs nothing,
    /// unless it would be nested past the limit here and has to be read again; a set stop ends the
    /// request for it too.
    ///
    /// # Errors
    ///
    /// [`Ended`] where `budget` ran out or `stop` was set. Nothing is then known of the curve: it
    /// is read again when next asked for.
    pub fn curve_paid(
        &mut self,
        id: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> core::result::Result<Result<Arc<Curve>>, Ended> {
        stop.check().map_err(Ended::Stopped)?;
        let mut work = Work {
            by: Some((budget, stop)),
            ..Work::free()
        };
        let got = self.curve_in(id, 0, &mut work);
        match work.ended {
            Some(why) => Err(why),
            None => Ok(self.named(got)),
        }
    }

    /// Takes `read` for the curve in space `#id`, an entity that this module has no form for: one
    /// with no curve nested in it. What is made from it, a trim or an offset, then reads as from any
    /// other curve.
    pub fn give_curve(&mut self, id: u64, read: Curve) {
        let key = curve_key(id, self.space());
        self.curves.whole.insert(key, (Ok(Arc::new(read)), 0));
    }

    /// Takes `read` for the surface `#id`, as [`Self::give_curve`].
    pub fn give_surface(&mut self, id: u64, read: Surface) {
        self.surfaces.whole.insert(id, (Ok(Arc::new(read)), 0));
    }

    fn curve_in(&mut self, id: u64, depth: usize, work: &mut Work<'_>) -> Result<Arc<Curve>> {
        self.curve_at(id, self.space(), depth, work)
    }

    /// A curve in `sp`. One that reads, or that is itself at fault, is read once per id and space.
    fn curve_at(
        &mut self,
        id: u64,
        sp: Space,
        depth: usize,
        work: &mut Work<'_>,
    ) -> Result<Arc<Curve>> {
        let key = curve_key(id, sp);
        if let Some(known) = self.curves.get(&key, depth) {
            return self.again(known, depth);
        }
        self.kept(
            |r| &mut r.curves,
            (key, id, depth),
            work,
            |r, work| r.read_curve(id, sp, depth, work),
        )
    }

    /// What was read before, as the read under way meets it.
    fn again<T>(&mut self, known: Known<T>, depth: usize) -> Result<Arc<T>> {
        self.cut |= known.cut;
        self.deepest = self.deepest.max(depth + known.levels);
        self.below = known.got.is_err();
        known.got
    }

    /// What `read` gives for `#id` at `depth`, kept under `key` as far as it holds elsewhere;
    /// not at all where `work` ended on the way.
    fn kept<K: Ord, T>(
        &mut self,
        of: impl FnOnce(&mut Self) -> &mut Kept<K, T>,
        (key, id, depth): (K, u64, usize),
        work: &mut Work<'_>,
        read: impl FnOnce(&mut Self, &mut Work<'_>) -> Result<T>,
    ) -> Result<Arc<T>> {
        work.charge(id, 1)?;
        let before = std::mem::replace(&mut self.cut, false);
        let deepest = std::mem::replace(&mut self.deepest, depth);
        self.below = false;
        let got = read(self, work).map(Arc::new);
        let got = got.map_err(|e| bare(self.ex, e.within(id)));
        let (cut, below) = (self.cut, self.below);
        let levels = self.deepest - depth;
        self.cut |= before;
        self.deepest = self.deepest.max(deepest);
        self.below = got.is_err();
        if work.ended.is_some() {
            return got;
        }
        let kept = of(self);
        match &got {
            Ok(read) if cut => {
                kept.partial.insert((key, depth), read.clone());
            }
            Err(_) if below => {}
            // A fault of its own is found once what is nested in it has been read: past the limit
            // with that, the depth is at fault, as for a reader that never read it.
            _ => {
                kept.whole.insert(key, (got.clone(), levels));
            }
        }
        got
    }

    /// The refusal of `#id`, nested deeper than is read.
    fn too_deep(&mut self, id: u64) -> P21Error {
        self.cut = true;
        self.met_limit = true;
        self.below = true;
        let limit = MAX_GEOM_DEPTH;
        Limit::TooDeep { id, limit }.into()
    }

    /// A 2D curve in a surface's parameter space, scaled by the surface's parameter units.
    fn curve_2d(
        &mut self,
        id: u64,
        kinds: (ParamKind, ParamKind),
        depth: usize,
        work: &mut Work<'_>,
    ) -> Result<Arc<Curve>> {
        let s = [self.factor(kinds.0), self.factor(kinds.1), 1.0];
        self.curve_at(id, Space::parameters(s), depth, work)
    }

    fn factor(&self, k: ParamKind) -> f64 {
        match k {
            ParamKind::Length => self.units.len,
            ParamKind::Angle => self.units.ang,
            ParamKind::Plain => 1.0,
        }
    }

    /// The factor of the radii of conic `#id` : its space's, which must be the
    /// same on both axes (a conic in a parameter space with an angle on one axis and a length
    /// on the other is not a conic in millimetres and radians).
    fn conic_scale(id: u64, sp: Space) -> Result<f64> {
        let [sx, sy, _] = sp.pts;
        if sx != sy {
            return Err(unsupported(id, ""));
        }
        Ok(sx)
    }

    fn read_curve(
        &mut self,
        id: u64,
        sp: Space,
        depth: usize,
        work: &mut Work<'_>,
    ) -> Result<Curve> {
        if depth > MAX_GEOM_DEPTH {
            return Err(self.too_deep(id));
        }
        let e = entity(self.ex, id)?;
        if e.is_complex() {
            return self.bspline_curve(id, e, sp, work);
        }
        let f = Fields::of(id, e);
        let name = e.name();
        match name {
            "LINE" => {
                let origin = self.point_in(f.reference(1)?, sp)?;
                let vector = self.vector_in(f.reference(2)?, sp)?;
                Ok(Curve::Line { origin, vector })
            }
            "CIRCLE" => {
                let k = Self::conic_scale(id, sp)?;
                let position = self.placement_in(f.reference(1)?, sp)?;
                Ok(Curve::Circle {
                    position,
                    radius: positive(id, f.scaled(2, k)?, InvalidValue::CircleRadius)?,
                })
            }
            "ELLIPSE" => {
                let k = Self::conic_scale(id, sp)?;
                let position = self.placement_in(f.reference(1)?, sp)?;
                let what = InvalidValue::EllipseSemiAxis;
                Ok(Curve::Ellipse {
                    position,
                    semi_axis_1: positive(id, f.scaled(2, k)?, what)?,
                    semi_axis_2: positive(id, f.scaled(3, k)?, what)?,
                })
            }
            "HYPERBOLA" => {
                let k = Self::conic_scale(id, sp)?;
                let position = self.placement_in(f.reference(1)?, sp)?;
                let what = InvalidValue::HyperbolaSemiAxis;
                Ok(Curve::Hyperbola {
                    position,
                    semi_axis: positive(id, f.scaled(2, k)?, what)?,
                    semi_imag_axis: positive(id, f.scaled(3, k)?, what)?,
                })
            }
            "PARABOLA" => {
                let k = Self::conic_scale(id, sp)?;
                let position = self.placement_in(f.reference(1)?, sp)?;
                let focal_dist = f.scaled(2, k)?;
                if focal_dist == 0.0 {
                    return invalid(id, InvalidValue::ParabolaFocalDistance);
                }
                Ok(Curve::Parabola {
                    position,
                    focal_dist,
                })
            }
            "B_SPLINE_CURVE_WITH_KNOTS"
            | "BEZIER_CURVE"
            | "UNIFORM_CURVE"
            | "QUASI_UNIFORM_CURVE" => self.bspline_curve(id, e, sp, work),
            "POLYLINE" => {
                let ids = f.list(1, "a list of 2 to 1 000 000 points")?;
                if ids.len() < 2 {
                    return Err(f.bad(1, "a list of 2 to 1 000 000 points"));
                }
                too_many(id, Counted::Points, ids.len())?;
                work.pay(id, ids.len())?;
                let pts = ids
                    .iter()
                    .enumerate()
                    .map(|(k, c)| {
                        work.poll(id, k)?;
                        let r = c.as_ref_id().ok_or_else(|| f.bad(1, "point references"))?;
                        self.point_in(r, sp)
                    })
                    .collect::<Result<_>>()?;
                Ok(Curve::Polyline(pts))
            }
            "TRIMMED_CURVE" => {
                let basis = self.curve_at(f.reference(1)?, sp, depth + 1, work)?;
                // A trimmed curve's parameters are its basis's: angles on a conic, also through
                // an offset, trimmed or surface curve of one; plain numbers otherwise.
                let kind = Self::curve_param_kind(&basis);
                let trim_1 = self.trims(f, 2, kind, sp)?;
                let trim_2 = self.trims(f, 3, kind, sp)?;
                let sense = f.boolean(4)?;
                let preference = match f.enumeration(5) {
                    Some("CARTESIAN") => TrimPreference::Cartesian,
                    Some("PARAMETER") => TrimPreference::Parameter,
                    _ => TrimPreference::Unspecified,
                };
                Ok(Curve::Trimmed {
                    basis,
                    trim_1,
                    trim_2,
                    sense,
                    preference,
                })
            }
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" | "BOUNDED_SURFACE_CURVE"
                if sp.dim == Dim::Three =>
            {
                let kind = match name {
                    "SEAM_CURVE" => SurfaceCurveKind::Seam,
                    "INTERSECTION_CURVE" => SurfaceCurveKind::Intersection,
                    "BOUNDED_SURFACE_CURVE" => SurfaceCurveKind::BoundedSurface,
                    _ => SurfaceCurveKind::Surface,
                };
                let curve_3d = self.curve_in(f.reference(1)?, depth + 1, work)?;
                // A list that is none, or one longer than a curve has sides, is one item that
                // does not read, by the curve's own number. So is an item that is no reference.
                // An empty one is read as it stands: nothing in it is lost.
                let own = [Param::Unset];
                let items = f.get(2).and_then(Param::as_list);
                let items = items.filter(|l| l.len() <= 2).unwrap_or(&own);
                let mut associated = Vec::new();
                for item in items {
                    // The items after the one that ended the work were not reached.
                    if work.ended.is_some() {
                        break;
                    }
                    associated.push(if let Some(r) = item.as_ref_id() {
                        self.associated(r, depth + 1, work)
                    } else {
                        self.unread.insert(id);
                        Associated::Unread(id)
                    });
                }
                let master = match f.enumeration(3) {
                    Some("PCURVE_S1") => PreferredRep::PcurveS1,
                    Some("PCURVE_S2") => PreferredRep::PcurveS2,
                    _ => PreferredRep::Curve3d,
                };
                Ok(Curve::SurfaceCurve {
                    kind,
                    curve_3d,
                    associated,
                    master,
                })
            }
            "OFFSET_CURVE_3D" if sp.dim == Dim::Three => {
                let basis = self.curve_in(f.reference(1)?, depth + 1, work)?;
                let distance = self.length(f, 2)?;
                let self_intersect = f.logical(3)?;
                let ref_direction = self.direction_in(f.reference(4)?)?;
                Ok(Curve::OffsetCurve3d {
                    basis,
                    distance,
                    self_intersect,
                    ref_direction,
                })
            }
            "CURVE_REPLICA" if sp.dim == Dim::Three => {
                let parent = self.curve_in(f.reference(1)?, depth + 1, work)?;
                let transformation =
                    crate::product::operator(self.ex, f.reference(2)?, self.units)?;
                Ok(Curve::Replica {
                    parent,
                    transformation,
                })
            }
            _ => Err(unsupported(id, "")),
        }
    }

    /// The trims at position `i` of trimmed curve `f`, parameters in units of `kind`.
    fn trims(&self, f: Fields<'_>, i: usize, kind: ParamKind, sp: Space) -> Result<Vec<Trim>> {
        let items = f.list(i, "a list of one or two trims")?;
        if items.is_empty() || items.len() > 2 {
            return Err(f.bad(i, "a list of one or two trims"));
        }
        let at = f.slot(i).unwrap_or(0);
        items
            .iter()
            .map(|t| match t {
                Param::Ref(r) => Ok(Trim::Point(self.point_in(*r, sp)?)),
                Param::Typed { name, value } if name == "PARAMETER_VALUE" => Ok(Trim::Parameter(
                    scaled(f.id, at, number(f.id, at, Some(value))?, self.factor(kind))?,
                )),
                Param::Real(_) | Param::Int(_) => Ok(Trim::Parameter(scaled(
                    f.id,
                    at,
                    number(f.id, at, Some(t))?,
                    self.factor(kind),
                )?)),
                _ => Err(f.bad(i, "trims that are points or parameter values")),
            })
            .collect()
    }

    /// A `PCURVE`: its surface, and the one 2D curve of its `DEFINITIONAL_REPRESENTATION` in
    /// the surface's parameter units.
    pub fn pcurve(&mut self, id: u64) -> Result<Pcurve> {
        let got = self.pcurve_in(id, 0, &mut Work::free());
        self.named(got)
    }

    fn pcurve_in(&mut self, id: u64, depth: usize, work: &mut Work<'_>) -> Result<Pcurve> {
        self.read_pcurve(id, depth, work).map_err(|e| e.within(id))
    }

    fn read_pcurve(&mut self, id: u64, depth: usize, work: &mut Work<'_>) -> Result<Pcurve> {
        let e = entity(self.ex, id)?;
        if e.name() != "PCURVE" {
            return wrong_type(id, "PCURVE");
        }
        let f = Fields::of(id, e);
        let surface = self.surface_in(f.reference(1)?, depth, work)?;
        let rep_id = f.reference(2)?;
        let rep = entity(self.ex, rep_id)?;
        if rep.name() != "DEFINITIONAL_REPRESENTATION" {
            return wrong_type(rep_id, "DEFINITIONAL_REPRESENTATION");
        }
        let rf = Fields::of(rep_id, rep);
        let items = rf.list(1, "a list of representation items")?;
        let [item] = items else {
            return invalid(rep_id, InvalidValue::PcurveItems);
        };
        let c = item
            .as_ref_id()
            .ok_or_else(|| rf.bad(1, "a curve reference"))?;
        let kinds = Self::param_kinds(&surface);
        let curve = self.curve_2d(c, kinds, depth, work)?;
        Ok(Pcurve { surface, curve })
    }

    /// An item of a surface curve's associated geometry. Whatever is wrong with it, or with the
    /// surface it lies on, is that item's alone: the curve in space is read before it and says
    /// where the curve runs, so the item is only named ([`Associated::Unread`],
    /// [`Self::unread_associated`]).
    fn associated(&mut self, id: u64, depth: usize, work: &mut Work<'_>) -> Associated {
        if self.on_locally_refined(id) {
            return Associated::Unread(id);
        }
        let on_curve = self.ex.get(id).is_some_and(|e| e.name() == "PCURVE");
        let read = if on_curve {
            self.pcurve_in(id, depth, work).map(Associated::Pcurve)
        } else {
            self.surface_in(id, depth, work).map(Associated::Surface)
        };
        // Its fault ends here.
        self.below = false;
        read.unwrap_or_else(|_| {
            // One that the end of the work kept from being read is not known to be at fault.
            if work.ended.is_none() {
                self.unread.insert(id);
            }
            Associated::Unread(id)
        })
    }

    /// Whether `#id` is a surface that is, or is made from, a locally refined spline, or a `PCURVE` on
    /// one.
    fn on_locally_refined(&self, id: u64) -> bool {
        let of = |id: u64, name: &str| {
            let e = self.ex.get(id).filter(|e| e.name() == name)?;
            Fields::of(id, e).opt_ref(1)
        };
        let mut next = Some(of(id, "PCURVE").unwrap_or(id));
        for _ in 0..=MAX_GEOM_DEPTH {
            let Some(e) = next.and_then(|id| self.ex.get(id)) else {
                return false;
            };
            if LOCALLY_REFINED.iter().any(|name| e.has(name)) {
                return true;
            }
            next = made_from(e);
        }
        false
    }

    /// How a surface's (u, v) parameters scale from file units. Recursion follows the
    /// surface's own basis and profile links, which reading bounded by [`MAX_GEOM_DEPTH`].
    fn param_kinds(s: &Surface) -> (ParamKind, ParamKind) {
        use ParamKind::{Angle, Length, Plain};
        match s {
            Surface::Plane { .. } => (Length, Length),
            Surface::Cylinder { .. } | Surface::Cone { .. } => (Angle, Length),
            Surface::Sphere { .. } | Surface::Torus { .. } | Surface::DegenerateTorus { .. } => {
                (Angle, Angle)
            }
            Surface::Revolution { profile, .. } => (Angle, Self::curve_param_kind(profile)),
            Surface::Extrusion { profile, .. } => (Self::curve_param_kind(profile), Plain),
            Surface::BSpline(_) => (Plain, Plain),
            Surface::Offset { basis, .. }
            | Surface::RectangularTrimmed { basis, .. }
            | Surface::Replica { parent: basis, .. } => Self::param_kinds(basis),
        }
    }

    /// How a curve's parameter scales from file units (bounded like [`Self::param_kinds`]).
    fn curve_param_kind(c: &Curve) -> ParamKind {
        match c {
            Curve::Circle { .. } | Curve::Ellipse { .. } => ParamKind::Angle,
            Curve::Trimmed { basis, .. }
            | Curve::OffsetCurve3d { basis, .. }
            | Curve::Replica { parent: basis, .. } => Self::curve_param_kind(basis),
            Curve::SurfaceCurve { curve_3d, .. } => Self::curve_param_kind(curve_3d),
            _ => ParamKind::Plain,
        }
    }

    fn bspline_curve(
        &mut self,
        id: u64,
        e: &Instance,
        sp: Space,
        work: &mut Work<'_>,
    ) -> Result<Curve> {
        let (base, with_knots) =
            bspline_params(id, e, "B_SPLINE_CURVE", "B_SPLINE_CURVE_WITH_KNOTS")?;
        let degree = degree(base, 1)?;
        let ids = base.list(2, "a list of control points")?;
        too_many(id, Counted::ControlPoints, ids.len())?;
        let rational = e.record("RATIONAL_B_SPLINE_CURVE").map(<[Param]>::first);
        let weighed = rational.flatten().and_then(Param::as_list);
        let listed = with_knots.map_or(0, |k| k.items(0) + k.items(1));
        work.pay(id, ids.len() + listed + weighed.map_or(0, <[Param]>::len))?;
        let points: Vec<P3> = ids
            .iter()
            .enumerate()
            .map(|(k, c)| {
                work.poll(id, k)?;
                let r = c
                    .as_ref_id()
                    .ok_or_else(|| base.bad(2, "control point references"))?;
                self.point_in(r, sp)
            })
            .collect::<Result<_>>()?;
        let ((knots, multiplicities, used), knot_spec) = if let Some(k) = with_knots {
            (
                knots(k, 0, 1, points.len(), degree, work)?,
                knot_spec(k.get(2)),
            )
        } else {
            let spec = spec_of_type(e);
            (implied_knots(id, spec, points.len(), degree)?, spec)
        };
        let weights = match rational {
            Some(w) => Some(kept(weights(id, 0, w, points.len(), work)?, &used)),
            None => None,
        };
        if used.len() < points.len() {
            self.unused_points.insert(id, points.len() - used.len());
        }
        Ok(Curve::BSpline(Box::new(BSplineCurve {
            degree,
            points: kept(points, &used),
            weights,
            knots,
            multiplicities,
            form: curve_form(base.get(3)),
            closed: logical_of(base.get(4)).unwrap_or(Logical::Unknown),
            self_intersect: logical_of(base.get(5)).unwrap_or(Logical::Unknown),
            knot_spec,
        })))
    }

    /// A surface entity.
    pub fn surface(&mut self, id: u64) -> Result<Arc<Surface>> {
        let got = self.surface_in(id, 0, &mut Work::free());
        self.named(got)
    }

    fn surface_in(&mut self, id: u64, depth: usize, work: &mut Work<'_>) -> Result<Arc<Surface>> {
        if let Some(known) = self.surfaces.get(&id, depth) {
            return self.again(known, depth);
        }
        if depth > MAX_GEOM_DEPTH {
            return Err(self.too_deep(id));
        }
        self.kept(
            |r| &mut r.surfaces,
            (id, id, depth),
            work,
            |r, work| r.read_surface(id, depth, work),
        )
    }

    fn read_surface(&mut self, id: u64, depth: usize, work: &mut Work<'_>) -> Result<Surface> {
        let e = entity(self.ex, id)?;
        if e.is_complex() {
            return self.bspline_surface(id, e, work);
        }
        let f = Fields::of(id, e);
        let position = |r: &Self| r.placement_in(f.reference(1)?, r.space());
        match e.name() {
            "PLANE" => Ok(Surface::Plane {
                position: position(self)?,
            }),
            "CYLINDRICAL_SURFACE" => Ok(Surface::Cylinder {
                position: position(self)?,
                radius: positive(id, self.length(f, 2)?, InvalidValue::CylinderRadius)?,
            }),
            "CONICAL_SURFACE" => {
                let radius = self.length(f, 2)?;
                let semi_angle = self.angle(f, 3)?;
                // ISO 10303-42 rules only the cone's radius (>= 0): a zero or tiny semi-angle
                // is the cylinder the same formula gives, or a cone a rounding error from it,
                // read as written; the build reads one within its accuracy of its cylinder as
                // that cylinder (`scx_step::geom::round_cone::cylinder`, #33979).
                if radius < 0.0 || !semi_angle.is_finite() || semi_angle.abs() >= MAX_SEMI_ANGLE {
                    return invalid(id, InvalidValue::ConeShape);
                }
                Ok(Surface::Cone {
                    position: position(self)?,
                    radius,
                    semi_angle,
                })
            }
            "SPHERICAL_SURFACE" => Ok(Surface::Sphere {
                position: position(self)?,
                radius: positive(id, self.length(f, 2)?, InvalidValue::SphereRadius)?,
            }),
            "TOROIDAL_SURFACE" | "DEGENERATE_TOROIDAL_SURFACE" => {
                let major_radius = self.length(f, 2)?;
                let minor_radius =
                    positive(id, self.length(f, 3)?, InvalidValue::TorusMinorRadius)?;
                // A negative major radius (outside the schema, which some writers use for a
                // spindle torus) is the same formula: its tube on the other side of the axis.
                if !major_radius.is_finite() {
                    return invalid(id, InvalidValue::TorusMajorRadius);
                }
                let position = position(self)?;
                if e.name() == "DEGENERATE_TOROIDAL_SURFACE" {
                    let select_outer = f.boolean(4)?;
                    Ok(Surface::DegenerateTorus {
                        position,
                        major_radius,
                        minor_radius,
                        select_outer,
                    })
                } else {
                    Ok(Surface::Torus {
                        position,
                        major_radius,
                        minor_radius,
                    })
                }
            }
            "B_SPLINE_SURFACE_WITH_KNOTS"
            | "BEZIER_SURFACE"
            | "UNIFORM_SURFACE"
            | "QUASI_UNIFORM_SURFACE" => self.bspline_surface(id, e, work),
            "SURFACE_OF_REVOLUTION" => {
                let profile = self.curve_in(f.reference(1)?, depth + 1, work)?;
                let axis = self.axis1_in(f.reference(2)?)?;
                Ok(Surface::Revolution { profile, axis })
            }
            "SURFACE_OF_LINEAR_EXTRUSION" => {
                let profile = self.curve_in(f.reference(1)?, depth + 1, work)?;
                let vector =
                    self.vector_in(f.reference(2)?, Space::model(self.units.len, Dim::Three))?;
                Ok(Surface::Extrusion { profile, vector })
            }
            "OFFSET_SURFACE" => {
                let basis = self.surface_in(f.reference(1)?, depth + 1, work)?;
                let distance = self.length(f, 2)?;
                let self_intersect = f.logical(3)?;
                Ok(Surface::Offset {
                    basis,
                    distance,
                    self_intersect,
                })
            }
            "RECTANGULAR_TRIMMED_SURFACE" => {
                let basis = self.surface_in(f.reference(1)?, depth + 1, work)?;
                let (ku, kv) = Self::param_kinds(&basis);
                let (fu, fv) = (self.factor(ku), self.factor(kv));
                Ok(Surface::RectangularTrimmed {
                    u1: f.scaled(2, fu)?,
                    u2: f.scaled(3, fu)?,
                    v1: f.scaled(4, fv)?,
                    v2: f.scaled(5, fv)?,
                    u_sense: f.boolean(6)?,
                    v_sense: f.boolean(7)?,
                    basis,
                })
            }
            "SURFACE_REPLICA" => {
                let parent = self.surface_in(f.reference(1)?, depth + 1, work)?;
                let transformation =
                    crate::product::operator(self.ex, f.reference(2)?, self.units)?;
                Ok(Surface::Replica {
                    parent,
                    transformation,
                })
            }
            _ => Err(unsupported(id, "")),
        }
    }

    fn bspline_surface(&mut self, id: u64, e: &Instance, work: &mut Work<'_>) -> Result<Surface> {
        let (base, with_knots) =
            bspline_params(id, e, "B_SPLINE_SURFACE", "B_SPLINE_SURFACE_WITH_KNOTS")?;
        let (u_degree, v_degree) = (degree(base, 1)?, degree(base, 2)?);
        let rows = base.list(3, "a list of control point rows")?;
        let listed = with_knots.map_or(0, |k| (0..4).map(|i| k.items(i)).sum());
        work.pay(id, rows.len() + listed)?;
        let mut points: Vec<Vec<P3>> = Vec::new();
        let mut total = 0usize;
        for r in rows {
            let r = r
                .as_list()
                .ok_or_else(|| base.bad(3, "a list of control point rows"))?;
            total = total.saturating_add(r.len());
            if total > MAX_CTRL {
                // Report the whole net's size, not where the count stopped.
                let all = rows
                    .iter()
                    .filter_map(Param::as_list)
                    .fold(0usize, |n, r| n.saturating_add(r.len()));
                too_many(id, Counted::ControlPoints, all)?;
            }
            work.pay(id, r.len())?;
            points.push(
                r.iter()
                    .enumerate()
                    .map(|(k, c)| {
                        work.poll(id, k)?;
                        let p = c
                            .as_ref_id()
                            .ok_or_else(|| base.bad(3, "control point references"))?;
                        self.point_in(p, self.space())
                    })
                    .collect::<Result<_>>()?,
            );
        }
        let nu = points.len();
        let nv = points.first().map_or(0, Vec::len);
        if nu == 0 || nv == 0 || points.iter().any(|r| r.len() != nv) {
            return invalid(id, InvalidValue::ControlNet);
        }
        let (u, v, knot_spec) = if let Some(k) = with_knots {
            (
                knots(k, 0, 2, nu, u_degree, work)?,
                knots(k, 1, 3, nv, v_degree, work)?,
                knot_spec(k.get(4)),
            )
        } else {
            let spec = spec_of_type(e);
            (
                implied_knots(id, spec, nu, u_degree)?,
                implied_knots(id, spec, nv, v_degree)?,
                spec,
            )
        };
        let (u_knots, u_multiplicities, u_used) = u;
        let (v_knots, v_multiplicities, v_used) = v;
        let weights = match e.record("RATIONAL_B_SPLINE_SURFACE") {
            Some(r) => {
                let Some(w) = r.first().and_then(Param::as_list) else {
                    return refuse(
                        id,
                        EntityCause::BadParam {
                            index: 0,
                            expected: "a list of weight rows",
                        },
                    );
                };
                if w.len() != nu {
                    return invalid(id, InvalidValue::NetWeightCount);
                }
                Some(
                    w.iter()
                        .map(|row| {
                            work.pay(id, row.as_list().map_or(0, <[_]>::len))?;
                            weights(id, 0, Some(row), nv, work)
                        })
                        .collect::<Result<_>>()?,
                )
            }
            None => None,
        };
        let unused = nu * nv - u_used.len() * v_used.len();
        if unused > 0 {
            self.unused_points.insert(id, unused);
        }
        Ok(Surface::BSpline(Box::new(BSplineSurface {
            u_degree,
            v_degree,
            points: kept_net(points, &u_used, &v_used),
            weights: weights.map(|w| kept_net(w, &u_used, &v_used)),
            u_knots,
            u_multiplicities,
            v_knots,
            v_multiplicities,
            form: surface_form(base.get(4)),
            u_closed: logical_of(base.get(5)).unwrap_or(Logical::Unknown),
            v_closed: logical_of(base.get(6)).unwrap_or(Logical::Unknown),
            self_intersect: logical_of(base.get(7)).unwrap_or(Logical::Unknown),
            knot_spec,
        })))
    }
}
