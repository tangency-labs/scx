// Written for solidcorex. Apache-2.0.
//! The closed NURBS solid: one face on a B-spline surface that closes on itself in `u` and
//! pinches to a point at each end of `v`, the shape of the standard biquadratic NURBS ball.
//!
//! The topology is the sphere's ([`sphere`](crate::sphere)): 2 vertices (the poles), 3 edges
//! (the seam, the iso-curve at the start of `u` used twice in opposite senses, and the two
//! poles' collapsed edges) and 1 face over the whole domain. Every edge is exact: the seam is
//! the surface's own iso-curve ([`NurbsSurface::iso`], the boundary row of the net, copied) and
//! every pcurve is a line in uv whose parameter is the edge's own, as in
//! [`nurbs_sheet`](crate::nurbs_sheet).
//!
//! The surface's normal, `S_u x S_v`, must be outward: the face's front is the outside. The
//! constructor estimates the enclosed volume by the divergence theorem (a 4-point Gauss rule on
//! every knot span in both directions) and refuses a surface whose estimate is not above zero,
//! as [`NurbsSolidFault::Inward`]; it does not test that the surface meets itself.

use core::fmt;
use scx_brep::op::Cx;
use std::sync::Arc;

use scx_brep::{EdgeUse, FaceId, LoopRecord, UseGeom};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::consts::GAUSS_LEGENDRE_4;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};

/// The face of a [`nurbs_solid`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NurbsSolidFaces {
    /// The one face, its normal outward.
    pub face: FaceId,
}

/// Why a surface is refused as the whole boundary of a solid.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NurbsSolidFault {
    /// The surface does not close in `u`: its first and last rows of control points are
    /// `gap` mm apart at the farthest.
    OpenSeam {
        /// The farthest the two rows' control points are apart (mm).
        gap: f64,
    },
    /// The seam's two rows have the same control points but not the same weights, so the
    /// surface is not continuous across it.
    SeamWeights,
    /// An end of `v` is not a point: the surface's boundary there is `spread` mm across.
    /// `end` is 0 for the start of `v` and 1 for its end.
    NotPole {
        /// Which end of `v`.
        end: usize,
        /// How far the boundary's control points spread (mm).
        spread: f64,
    },
    /// The two poles are the same point (a surface that closes on itself in `v` too has no
    /// seam edge to build here).
    PolesMeet,
    /// The surface's normal `S_u x S_v` points inward: the volume it encloses, by the
    /// divergence theorem over a Gauss rule on every knot span, is `volume` mm cubed (not
    /// above zero). The number is an estimate whose sign is what is decided.
    Inward {
        /// The volume, signed (mm cubed).
        volume: f64,
    },
}

impl fmt::Display for NurbsSolidFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::OpenSeam { gap } => write!(
                f,
                "the surface does not close in u: its end rows are {gap} mm apart"
            ),
            Self::SeamWeights => {
                write!(f, "the surface's end rows have different weights in u")
            }
            Self::NotPole { end, spread } => write!(
                f,
                "the surface's boundary at the {} of v is {spread} mm across, not a point",
                if end == 0 { "start" } else { "end" }
            ),
            Self::PolesMeet => write!(f, "the surface's two poles are the same point"),
            Self::Inward { volume } => write!(
                f,
                "the surface's normal points inward: it encloses a volume of {volume} mm^3"
            ),
        }
    }
}

impl core::error::Error for NurbsSolidFault {}

const fn refuse(fault: NurbsSolidFault) -> MakeError {
    MakeError::Refused(Refusal::NurbsSolid(fault))
}

/// The most the control points of `iso` are from its first, and the first.
fn spread(iso: &NurbsCurve<3>) -> Option<(Point3, f64)> {
    let first = Point3::from(*iso.points().first()?);
    let far = iso
        .points()
        .iter()
        .map(|&q| first.distance(Point3::from(q)))
        .fold(0.0, f64::max);
    Some((first, far))
}

/// The distinct knots of `axis` inside the surface's domain, in order, ends included.
fn spans(surface: &NurbsSurface<3>, axis: ParamAxis, ends: (f64, f64)) -> Vec<f64> {
    let mut out = vec![ends.0];
    for &k in surface.knots(axis) {
        if k > ends.0 && k < ends.1 && out.last().is_some_and(|&l| k > l) {
            out.push(k);
        }
    }
    out.push(ends.1);
    out
}

/// An estimate of the volume the surface encloses about `centre`: `1/3 integral of
/// (S - centre) . (S_u x S_v)`, a 4-point rule on every knot span.
fn enclosed(surface: &NurbsSurface<3>, centre: Point3, ends: [(f64, f64); 2]) -> Option<f64> {
    let (us, vs) = (
        spans(surface, ParamAxis::U, ends[0]),
        spans(surface, ParamAxis::V, ends[1]),
    );
    let mut sum = 0.0;
    for ((u0, u1), (v0, v1)) in us
        .windows(2)
        .filter_map(|w| Some((*w.first()?, *w.get(1)?)))
        .flat_map(|u| {
            vs.windows(2)
                .filter_map(|w| Some((*w.first()?, *w.get(1)?)))
                .map(move |v| (u, v))
        })
    {
        let (hu, hv) = (0.5 * (u1 - u0), 0.5 * (v1 - v0));
        for (xu, wu) in GAUSS_LEGENDRE_4 {
            for (xv, wv) in GAUSS_LEGENDRE_4 {
                let at = [u0 + hu * (1.0 + xu), v0 + hv * (1.0 + xv)];
                let jet = surface
                    .jet::<1>(at, [Approach::Above, Approach::Above])
                    .ok()?;
                let (s, su, sv) = (jet.point(), jet.get(1, 0)?, jet.get(0, 1)?);
                let r = Vec3::new(s[0] - centre.x, s[1] - centre.y, s[2] - centre.z);
                let n = Vec3::from(su).cross(Vec3::from(sv));
                sum += wu * wv * hu * hv * r.dot(n);
            }
        }
    }
    Some(sum / 3.0)
}

/// The solid bounded by the one face of `surface`, over its whole domain: the surface closes
/// on itself in `u` (its first and last rows of control points are one row, a seam) and each
/// end of `v` is a pole (its boundary row is a point). Its normal `S_u x S_v` is outward.
///
/// Built with its topology known: 2 vertices, 3 edges (the seam and the two poles' collapsed
/// edges) and 1 face, every pcurve a line in uv, the solid and outside regions decided.
///
/// # Errors
///
/// [`Refusal::NurbsSolid`] naming the [`NurbsSolidFault`] for a surface that does not close
/// in `u` or has no pole at an end of `v`; [`Unsupported::NurbsFace`] for a surface whose
/// domain's ends no knot insertion reaches (unclamped); [`MakeError::Defect`] if the body is
/// refused by `finish`; [`MakeError::Full`] if a table runs out of ids.
pub fn nurbs_solid(
    surface: NurbsSurface<3>,
    cx: &mut Cx<'_>,
) -> Result<Made<NurbsSolidFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let zone = doc.resolution().zone().mm();
    let d = surface.domain();
    let (ui, vi) = (d.x_interval(), d.y_interval());
    let (u0, u1, v0, v1) = (ui.min(), ui.max(), vi.min(), vi.max());
    let unreached = |_| MakeError::Unsupported(Unsupported::NurbsFace);
    let seam = surface.iso(ParamAxis::U, u0).map_err(unreached)?;
    let other = surface.iso(ParamAxis::U, u1).map_err(unreached)?;
    let gap = seam
        .points()
        .iter()
        .zip(other.points())
        .map(|(&a, &b)| Point3::from(a).distance(Point3::from(b)))
        .fold(0.0, f64::max);
    if seam.points().len() != other.points().len() || gap > zone {
        return Err(refuse(NurbsSolidFault::OpenSeam { gap }));
    }
    if let (Some(a), Some(b)) = (seam.weights(), other.weights()) {
        let scale = a.iter().chain(b).fold(0.0_f64, |m, &w| m.max(w.abs()));
        if a.iter()
            .zip(b)
            .any(|(&x, &y)| (x - y).abs() > 1e-12 * scale)
        {
            return Err(refuse(NurbsSolidFault::SeamWeights));
        }
    }
    let mut poles = [Point3::ORIGIN; 2];
    for (end, (slot, v)) in poles.iter_mut().zip([v0, v1]).enumerate() {
        let iso = surface.iso(ParamAxis::V, v).map_err(unreached)?;
        let (first, far) = spread(&iso).ok_or(MakeError::Defect(Defect::Interval))?;
        if far > zone {
            return Err(refuse(NurbsSolidFault::NotPole { end, spread: far }));
        }
        *slot = first;
    }
    let [south, north] = poles;
    if south.distance(north) <= zone {
        return Err(refuse(NurbsSolidFault::PolesMeet));
    }
    let volume = enclosed(&surface, south, [(u0, u1), (v0, v1)])
        .ok_or(MakeError::Defect(Defect::Interval))?;
    if volume.is_nan() || volume <= 0.0 {
        return Err(refuse(NurbsSolidFault::Inward { volume }));
    }
    let nurbs = Arc::new(surface);
    let surface = Surface::Nurbs(Arc::clone(&nurbs));
    let mut asm = Assembly::new(doc)?;
    let (sv, nv) = (asm.vertex(south)?, asm.vertex(north)?);
    let interval = Extent1d::new(v0, v1).ok_or(MakeError::Defect(Defect::Interval))?;
    let meridian = asm.edge(Curve::Nurbs(Arc::new(seam)), interval, [sv, nv])?;
    let (sp, np) = (asm.collapsed(sv)?, asm.collapsed(nv)?);
    let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
    let line = |o: Point2, d: Vec2| {
        Line2::new(o, d)
            .map(Curve2::Line)
            .map_err(|e| MakeError::Defect(Defect::Curve(e)))
    };
    let pcurve = |curve: Curve2, interval: Extent1d| UseGeom::Pcurve { curve, interval };
    let up = Vec2::new(0.0, 1.0);
    let (p00, p10, p11, p01) = (
        Point2::new(u0, v0),
        Point2::new(u1, v0),
        Point2::new(u1, v1),
        Point2::new(u0, v1),
    );
    // Down the seam, forwards round the south pole (the face lies above it), up the seam a
    // period on, backwards round the north pole: counter-clockwise in uv.
    let uses = vec![
        EdgeUse::new(
            meridian,
            Sense::Reversed,
            pcurve(line(Point2::new(u0, 0.0), up)?, interval),
        ),
        EdgeUse::new(sp, Sense::Forward, pcurve(line(p00, p10 - p00)?, unit)),
        EdgeUse::new(
            meridian,
            Sense::Forward,
            pcurve(line(Point2::new(u1, 0.0), up)?, interval),
        ),
        EdgeUse::new(np, Sense::Forward, pcurve(line(p11, p01 - p11)?, unit)),
    ];
    let face = asm.face_records(surface, vec![LoopRecord::new(uses)])?;
    Ok(Made {
        body: asm.finish()?,
        faces: NurbsSolidFaces { face },
    })
}
