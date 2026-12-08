// Written for solidcorex. Apache-2.0.
//! What kind of surface a NURBS surface is within an accuracy, the pin's `surface_type`
//! (nurbs slice 20): an analytic kind proved by [`recognize`], else a general surface of
//! revolution, an extrusion or a ruled surface read at stations, else free form.
//!
//! | solidcore at the pin (`nurbs::srf_nurb`) | here |
//! |---|---|
//! | `Surface::surface_type` (`N_SrfType`), `SurfaceType`, `SurfaceKind` | [`surface_shape`], [`SurfaceShape`] |
//! | `TypeFinder::plane`; `TypeFinder::revolution` for a cylinder, cone, sphere or torus | [`SurfaceShape::Analytic`] from [`recognize`], certified |
//! | `TypeFinder::revolution` for any other profile (`NL_NREVOLUTION`) | [`SurfaceShape::Revolution`] ([`RevolvedShape`]) |
//! | `TypeFinder::ruled`, `curves_are_coincident` on the translated boundary | [`SurfaceShape::Ruled`] ([`RuledShape`], [`Rulings`]) |
//! | the pin's `dir` | [`RevolvedShape::circles_along`], [`RuledShape::rulings_along`] |
//! | the pin's flat outputs `AA` .. `h`, `curA`, `curB` | the fields of each kind ([`Recognized::surface`] for the analytic kinds) |
//!
//! In order, the first that answers:
//!
//! - **Analytic.** [`recognize`] over the surface's domain: a plane, sphere, cylinder, cone
//!   or torus with a proved bound of its deviation within the accuracy. One implementation
//!   per kind: the pin's corner-plane and circle-profile tests are not repeated.
//! - **Revolution.** The curves along the circles' direction (`u`, then `v`) at `2p + 1`
//!   stations per span of the other parameter (`p` its degree) are circles
//!   ([`NurbsCurve::shape`]), skipping those within [`MODEL_TOL`] of a point (a pole), whose
//!   centres lie within the accuracy of the line through their mean along the mean of their
//!   normals, whose normals are within it of that mean, and whose angles (degrees) are within
//!   it of their mean. The profile is the curve across at the start of the circles'
//!   parameter.
//! - **Ruled.** The curves along the rulings' direction (`u`, then `v`) at the same stations
//!   are lines. The boundary across at the start of the rulings' parameter moved by the mean
//!   ruling is the one at its end within the accuracy (homogeneous control points, the pin's
//!   `curves_are_coincident`) for an extrusion; otherwise the surface is ruled between them.
//!
//! The revolution and ruled tests read samples, as [`NurbsCurve::shape`] does, so they carry
//! [`Owed::SurfaceShapeSamples`]: a surface that passes is close to the kind at the samples,
//! not proved so between them.
//!
//! Deviations from the pin:
//! - The analytic kinds are proved, not tested on corners and stations: a flat surface with
//!   a curved boundary is a plane here (the pin also asks its boundary rows to be straight),
//!   and a surface the certificate does not prove within the accuracy is not that kind,
//!   whatever its samples show. A revolution whose profile is a line or a circle but which
//!   [`recognize`] does not prove is a [`RevolvedShape`] here, with that profile.
//! - A revolution test whose every station is a pole has no circle to read and does not
//!   pass; the pin divides by the count of none and goes on with NaN axes.
//! - [`NurbsCurve::shape`] answers [`CurveShape::FreeForm`] where the pin's `get_type`
//!   errors (its module docs), so a ruling it cannot read in its last test ends with no kind
//!   here and an error there.
//! - The boundaries of a ruled surface are the iso curves of [`NurbsSurface::iso`], at the
//!   domain's ends; the pin reads them at its first and last knots, the same on the clamped
//!   surfaces it builds.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::Accuracy;
use scx_nurbs::lines::MODEL_TOL;
use scx_nurbs::{CurveShape, NurbsCurve, Planarity};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Recognized, recognize};
use crate::error::SurfaceError;
use crate::surface::Surface;

/// What [`surface_shape`] recognised.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SurfaceShape {
    /// A plane, sphere, cylinder, cone or torus, proved within the accuracy (the pin's
    /// `NL_NPLANE`, `NL_NSPHERE`, `NL_NCYLINDER`, `NL_NCONE`, `NL_NTORUS`).
    Analytic(Recognized),
    /// A surface of revolution of another profile (`NL_NREVOLUTION`).
    Revolution(RevolvedShape),
    /// A ruled surface or an extrusion.
    Ruled(RuledShape),
    /// None of them (the pin's `NL_NFREEFORM`).
    FreeForm,
}

/// A surface of revolution found by [`surface_shape`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RevolvedShape {
    /// The parameter the circles run along (the pin's `dir`).
    pub circles_along: ParamAxis,
    /// The mean of the circles' centres, on the axis (the pin's `AA`).
    pub axis_point: [f64; 3],
    /// The mean of the circles' normals, not normalised, as the pin's (`BB`).
    pub axis: [f64; 3],
    /// The mean angle the circles sweep, in degrees (`al`).
    pub angle: f64,
    /// The profile, the curve across the circles at the start of their parameter (the
    /// pin's `curA`).
    pub profile: NurbsCurve<3>,
    /// The normal of the plane the profile lies in within the accuracy (the pin's `CC` when
    /// the profile is planar).
    pub plane_normal: Option<[f64; 3]>,
    /// [`Owed::SurfaceShapeSamples`]: the answer rests on samples.
    pub owed: Owed,
}

/// A ruled surface found by [`surface_shape`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RuledShape {
    /// The parameter the rulings run along (the pin's `dir`).
    pub rulings_along: ParamAxis,
    /// The boundary across the rulings at the start of their parameter (the pin's `curA`).
    pub first: NurbsCurve<3>,
    /// What the rulings make it.
    pub rulings: Rulings,
    /// [`Owed::SurfaceShapeSamples`]: the answer rests on samples.
    pub owed: Owed,
}

/// The kind of a [`RuledShape`] surface.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Rulings {
    /// [`RuledShape::first`] moved by `direction` is the other boundary within the accuracy (the
    /// pin's `NL_NEXTRUSION`).
    Extrusion {
        /// The mean of the rulings, first control point to last (`AA`; its length is `r1`).
        direction: [f64; 3],
    },
    /// Otherwise (`NL_NRULED`).
    Between {
        /// The boundary at the end of the rulings' parameter (`curB`).
        second: NurbsCurve<3>,
    },
}

/// What a test answered: the shape found, or go on to the next.
type Found = Option<SurfaceShape>;

/// The kind of surface `surface` is within `accuracy` (the pin's `surface_type`; module
/// docs): distances, and angle differences in degrees, within the accuracy's length in mm.
///
/// Leaf query: the certificate charges `budget` and polls `stop`.
///
/// # Errors
///
/// Those of [`recognize`] ([`SurfaceError::Exhausted`], [`SurfaceError::Stopped`],
/// [`SurfaceError::Defect`]) and of [`NurbsSurface::iso`].
pub fn surface_shape(
    surface: &NurbsSurface<3>,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SurfaceShape, SurfaceError> {
    let whole = Surface::Nurbs(Arc::new(surface.clone()));
    if let Some(found) = recognize(&whole, &surface.domain(), accuracy, budget, stop)? {
        return Ok(SurfaceShape::Analytic(found));
    }
    let tolerance = accuracy.reveal_length().mm();
    for along in [ParamAxis::U, ParamAxis::V] {
        if let Some(found) = revolution_shape(surface, along, tolerance)? {
            return Ok(found);
        }
    }
    for along in [ParamAxis::U, ParamAxis::V] {
        if let Some(found) = ruled_shape(surface, along, tolerance)? {
            return Ok(found);
        }
    }
    Ok(SurfaceShape::FreeForm)
}

/// The revolution test with circles along `along` (the pin's `TypeFinder::revolution`).
fn revolution_shape(
    s: &NurbsSurface<3>,
    along: ParamAxis,
    tolerance: f64,
) -> Result<Found, SurfaceError> {
    let across = along.opposite();
    let mut circles = Vec::new();
    for t in stations(s, across) {
        let curve = s.iso(across, t)?;
        if curve.is_degenerate(MODEL_TOL) {
            continue;
        }
        let CurveShape::Circle {
            center,
            normal,
            angle,
            ..
        } = curve.shape(tolerance)
        else {
            return Ok(None);
        };
        circles.push((center, normal, angle));
    }
    if circles.is_empty() {
        return Ok(None);
    }
    let f = 1.0 / circles.len() as f64;
    let (mut pa, mut na, mut aa) = ([0.0; 3], [0.0; 3], 0.0);
    for &(c, n, a) in &circles {
        pa = add(pa, c);
        na = add(na, n);
        aa += a;
    }
    let (pa, na, aa) = (scale(pa, f), scale(na, f), f * aa);
    let Some(axis) = unit(na).filter(|_| norm(na) >= tolerance) else {
        return Ok(None);
    };
    let foot = |p: [f64; 3]| add(pa, scale(axis, dot(sub(p, pa), axis)));
    if !circles.iter().all(|&(c, n, a)| {
        dist(c, foot(c)) <= tolerance && dist(n, na) <= tolerance && (aa - a).abs() <= tolerance
    }) {
        return Ok(None);
    }
    let profile = s.iso(along, domain_ends(s, along)[0])?;
    let plane_normal = match profile.planarity(tolerance) {
        Planarity::Flat { normal, .. } => Some(normal),
        Planarity::NotFlat { .. } | Planarity::NoPlane => None,
    };
    Ok(Some(SurfaceShape::Revolution(RevolvedShape {
        circles_along: along,
        axis_point: pa,
        axis: na,
        angle: aa,
        profile,
        plane_normal,
        owed: Owed::SurfaceShapeSamples,
    })))
}

/// The ruled test with rulings along `along` (the pin's `TypeFinder::ruled`).
fn ruled_shape(
    s: &NurbsSurface<3>,
    along: ParamAxis,
    tolerance: f64,
) -> Result<Found, SurfaceError> {
    let across = along.opposite();
    let stations = stations(s, across);
    let mut sum = [0.0; 3];
    for &t in &stations {
        let CurveShape::Line { direction, .. } = s.iso(across, t)?.shape(tolerance) else {
            return Ok(None);
        };
        sum = add(sum, direction);
    }
    if stations.is_empty() {
        return Ok(None);
    }
    let [a, b] = domain_ends(s, along);
    let first = s.iso(along, a)?;
    let second = s.iso(along, b)?;
    let direction = scale(sum, 1.0 / stations.len() as f64);
    let rulings = if coincident_moved(&first, direction, &second, tolerance) {
        Rulings::Extrusion { direction }
    } else {
        Rulings::Between { second }
    };
    Ok(Some(SurfaceShape::Ruled(RuledShape {
        rulings_along: along,
        first,
        rulings,
        owed: Owed::SurfaceShapeSamples,
    })))
}

/// The domain's ends along `axis`.
fn domain_ends(s: &NurbsSurface<3>, axis: ParamAxis) -> [f64; 2] {
    let (lo, hi) = s.knot_vector(axis).ends();
    [lo, hi]
}

/// The pin's stations along `axis`: `2p + 1` evenly spaced in each span of the domain (`p`
/// the degree along `axis`), the ends shared.
fn stations(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
    let [lo, hi] = domain_ends(s, axis);
    let mut breaks: Vec<f64> = s
        .knots(axis)
        .iter()
        .copied()
        .filter(|&k| lo <= k && k <= hi)
        .collect();
    breaks.dedup();
    let kh = 2 * s.degree(axis);
    let mut out = Vec::new();
    for (index, pair) in breaks.windows(2).enumerate() {
        let &[l, r] = pair else { continue };
        let step = (r - l) / kh as f64;
        for k in usize::from(index > 0)..=kh {
            out.push(if k == kh { r } else { l + k as f64 * step });
        }
    }
    out
}

/// Whether `a` moved by `by` has every homogeneous control point within `tolerance` of
/// `b`'s (the pin's `curves_are_coincident` on curves already compatible: the boundaries of
/// one surface share its knots and weights' layout).
fn coincident_moved(a: &NurbsCurve<3>, by: [f64; 3], b: &NurbsCurve<3>, tolerance: f64) -> bool {
    if a.knots() != b.knots() || a.points().len() != b.points().len() {
        return false;
    }
    let ones = || core::iter::repeat(1.0);
    let wa: Vec<f64> = a
        .weights()
        .map_or_else(|| ones().take(a.points().len()).collect(), <[f64]>::to_vec);
    let wb: Vec<f64> = b
        .weights()
        .map_or_else(|| ones().take(b.points().len()).collect(), <[f64]>::to_vec);
    let mut most = -1.0_f64;
    for (((&p, &q), &w), &v) in a.points().iter().zip(b.points()).zip(&wa).zip(&wb) {
        let (hp, hq) = (scale(add(p, by), w), scale(q, v));
        let d = sub(hp, hq);
        most = most.max((dot(d, d) + (w - v) * (w - v)).sqrt());
    }
    most < tolerance
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    a.map(|x| x * s)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(sub(a, b))
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let d = norm(a);
    let inv = 1.0 / d;
    (d > 0.0 && inv.is_finite()).then(|| scale(a, inv))
}
