// Written for solidcorex. Apache-2.0.
//! A curve from two views (row `IN4`, the pin's `intersect::views`): the 3D curves seen as
//! one curve along one direction and as another along a second, where the two curves'
//! extrusions along their directions meet.
//!
//! | pin | here |
//! |---|---|
//! | `curves_from_views(k, a, a_dir, b, b_dir)` | [`curves_from_views`]: the branches with their certificates, not copies as B-splines, and what the answer owes ([`Views::owed`]) |
//! | `views_do_not_meet(e)` | [`ViewsError::DoNotMeet`] |
//! | `both_ways`: `create_extrude` of the curve moved back by the reach | [`both_ways`]: the tensor product of the curve and a degree-1 run, exact |
//! | `intersect_surfaces_within` at `approx_tol3d` | [`general::intersect`](crate::general::intersect) with `within` the resolution's [`approx`](Resolution::approx) |
//! | `spline`: each meeting curve as a B-spline | the branches' curves are B-splines already |
//!
//! How far is a bound, not a search: a point `X` seen on both curves is `X = p + s â = q + t
//! b̂` with `p` on the first curve and `q` on the second. Its component across `b̂` gives
//! `|s| sin θ <= |q - p| <= D`, with `θ` the angle between the directions and `D` the
//! diagonal of the box around both curves' control points (a NURBS curve with positive
//! weights lies in their convex hull); `|t|` likewise. Each extrusion reaches
//! [`REACH_MARGIN`] times `D / sin θ` on either side, so the meeting curves end on the
//! curves' own ends, never on an extrusion's far edge.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError};
use scx_surface::Surface;

use crate::SsiError;
use crate::general::{self, Branch};

/// How many times the bound on a meeting point's distance from its curve each extrusion
/// reaches on either side of the curve: past the bound by as much again (the pin's
/// `REACH_MARGIN`).
pub const REACH_MARGIN: f64 = 2.0;

/// Why two views give no curve.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ViewsError {
    /// A direction with a coordinate that is not finite, or with no length.
    Direction,
    /// The directions are within the numeric zero of an angle of parallel, either way.
    Parallel,
    /// The curves' box has no size, or is not finite; or the reach it gives is not finite.
    NoSize,
    /// The extrusions do not meet: no branch (the pin's `NoIntersection`).
    DoNotMeet,
    /// An extrusion could not be built as a surface.
    Extrusion(NurbsSurfaceError),
    /// The intersector's own refusal.
    Ssi(SsiError),
}

impl core::fmt::Display for ViewsError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Direction => f.write_str("a view's direction is not finite or has no length"),
            Self::Parallel => f.write_str("the views' directions are parallel"),
            Self::NoSize => f.write_str("the curves' box has no size or is not finite"),
            Self::DoNotMeet => f.write_str("the views do not meet"),
            Self::Extrusion(e) => write!(f, "an extrusion could not be built: {e}"),
            Self::Ssi(e) => write!(f, "the extrusions' intersection failed: {e}"),
        }
    }
}

impl std::error::Error for ViewsError {}

/// [`curves_from_views`]'s answer: the meeting curves, and what a result built from them
/// owes.
#[derive(Debug, Clone)]
pub struct Views {
    /// The branches, each with its certificate against both extrusions.
    pub branches: Vec<Branch>,
    /// What a result built from the branches owes for a retry the intersector took, `None`
    /// where it took none ([`Traced::owed`](crate::general::Traced::owed): `Owed::ScxRetry`
    /// where a crossing run was written by the dense cubic after the march's proof of it
    /// refused, row PF1216). There is no `cx` here: the caller that holds one notes it.
    pub owed: Option<Basis>,
}

/// The 3D curves seen as `a` along `a_dir` and as `b` along `b_dir`: where `a` extruded
/// along `a_dir` meets `b` extruded along `b_dir`, both ways from each curve (module docs:
/// how far). The directions need not be unit vectors, nor the curves planar: a curve not
/// flat across its direction is seen as its shadow along it. Each branch carries its
/// certificate against both extrusions, traced to the resolution's approximation length,
/// with what the answer owes ([`Views::owed`]).
///
/// # Errors
///
/// [`ViewsError::Direction`], [`Parallel`](ViewsError::Parallel) and
/// [`NoSize`](ViewsError::NoSize) for the arguments; [`DoNotMeet`](ViewsError::DoNotMeet)
/// when no branch is found; [`Extrusion`](ViewsError::Extrusion) on a net that overflows;
/// [`Ssi`](ViewsError::Ssi) for the intersector's refusals, its budget and its stop.
pub fn curves_from_views(
    a: &NurbsCurve<3>,
    a_dir: Vec3,
    b: &NurbsCurve<3>,
    b_dir: Vec3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Views, ViewsError> {
    let finite = |v: Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
    if !finite(a_dir) || !finite(b_dir) {
        return Err(ViewsError::Direction);
    }
    let (Some(au), Some(bu)) = (a_dir.normalized(), b_dir.normalized()) else {
        return Err(ViewsError::Direction);
    };
    let (au, bu) = (au.as_vec(), bu.as_vec());
    let sine = au.cross(bu).length();
    if sine.is_nan() || sine < EFF_ZERO_RAD {
        return Err(ViewsError::Parallel);
    }
    let span = Extent3d::hull(
        a.points()
            .iter()
            .chain(b.points())
            .map(|&[x, y, z]| Point3::new(x, y, z)),
    )
    .map_or(f64::NAN, |e| e.size().length());
    if !(span.is_finite() && span > 0.0) {
        return Err(ViewsError::NoSize);
    }
    let reach = REACH_MARGIN * span / sine;
    if !reach.is_finite() {
        return Err(ViewsError::NoSize);
    }
    let sa = both_ways(a, au, reach).map_err(ViewsError::Extrusion)?;
    let sb = both_ways(b, bu, reach).map_err(ViewsError::Extrusion)?;
    let extent = |c: &NurbsCurve<3>| {
        let d = c.domain();
        Extent2d::from_bounds(d.min(), 0.0, d.max(), 1.0)
    };
    let (Some(ea), Some(eb)) = (extent(a), extent(b)) else {
        return Err(ViewsError::NoSize);
    };
    let acc = [Accuracy::ZERO; 2];
    let traced = general::intersect(
        &Surface::Nurbs(Arc::new(sa)),
        &ea,
        &Surface::Nurbs(Arc::new(sb)),
        &eb,
        acc,
        res,
        res.approx(),
        budget,
        stop,
    )
    .map_err(ViewsError::Ssi)?;
    if traced.branches.is_empty() {
        return Err(ViewsError::DoNotMeet);
    }
    Ok(Views {
        owed: traced.basis(),
        branches: traced.branches,
    })
}

/// `curve` extruded along the unit vector `unit` from `-reach` to `reach`: the curve in u
/// (its own knots, points and weights), a degree-1 run over `[0, 1]` in v. Exact: the
/// tensor product of the curve and a segment. The pin's `create_linear_sweep` moved back by
/// half its sweep, as `create_parallel_projection_curves` builds it.
///
/// # Errors
///
/// A net the curve's points and weights cannot make.
pub fn both_ways(
    curve: &NurbsCurve<3>,
    unit: Vec3,
    reach: f64,
) -> Result<NurbsSurface<3>, NurbsSurfaceError> {
    let ends = [unit * -reach, unit * reach];
    let rows = curve.points().len();
    let mut points = Vec::with_capacity(rows * 2);
    for &[x, y, z] in curve.points() {
        for d in ends {
            points.push([x + d.x, y + d.y, z + d.z]);
        }
    }
    let weights = match curve.weights() {
        Some(w) => Some(Net::new(rows, 2, w.iter().flat_map(|&w| [w, w]).collect())?),
        None => None,
    };
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|cause| {
        NurbsSurfaceError::BadKnots {
            axis: scx_nurbs_surface::ParamAxis::V,
            cause,
        }
    })?;
    NurbsSurface::new(
        curve.knot_vector().clone(),
        v,
        Net::new(rows, 2, points)?,
        weights,
    )
}
