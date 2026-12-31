// Written for solidcorex. Apache-2.0.
//! A face on a NURBS surface, bounded by a uv box or by a region of iso-lines (research 75
//! `MK15b`).
//!
//! The face is written by scx-brep's iso-line writer ([`scx_brep::iso_face`]): every edge an
//! exact iso-curve of the surface, every pcurve the boundary segment itself.
//!
//! A straight segment that is along neither `u` nor `v` is an oblique trim: its edge is the
//! surface restricted to the line exactly ([`scx_nurbs_surface::parameter_line::extract`],
//! row KC-5, SolidCraft's `nurbs_region_sheet`), its pcurve the line, its work charged to the
//! caller's budget (SolidCraft's fixed 16 000 000 units there is a speed guard, not a
//! refusal; row KS-49).
//!
//! [`nurbs_sheet_on_plane`] writes the face on the net's plane where its control hull is
//! proved to lie in one (SolidCraft's `nurbs_region_sheet_with_planar_support`, row KS-49).
//!
//! | SolidCraft kernel crate (`tspline.rs`) | here |
//! |---|---|
//! | `nurbs_region_sheet`, `nurbs_region_sheet_with_budget` | [`nurbs_sheet`] with a [`Bound::Region`] trim (the budget the caller's [`Cx`]) |
//! | `nurbs_region_sheet_with_planar_support`, `planar_supported` | [`nurbs_sheet_on_plane`] ([`scx_brep::iso_face::plane_sheet`]) |
//! | `recharted`, `fitted_nurbs_region_sheet` | not here: the body-level rechart (`fill::rechart_tensor`) is not in scx | What is not made stays
//! typed [`Unsupported`]: an arc segment waits on a curve-on-surface kind (step 5), and a boundary that meets itself other than
//! as a whole closed surface's is [`Unsupported::NurbsFace`], since its edges would need
//! merging. A surface closed in one parameter (a tube) over its whole domain is made with one
//! seam edge used twice, as a cylinder's face is, its ends rings or poles (a cone's apex, a
//! sphere's); closed in both (a torus), with its two seam edges each used twice. A side
//! the surface collapses to a point (a pole, as a cone's apex or a dome's) is accepted: its
//! two ends are one vertex and the edge between them is collapsed.

use scx_brep::op::Cx;
use std::sync::Arc;

use scx_brep::iso_face::{IsoFaceError, Loops, box_loops, iso_sheet, plane_sheet};
use scx_brep::{Document, FaceId};
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::NurbsSurface;
use scx_planar::Segment;
use scx_surface::{ProceduralError, Surface, SurfaceError};

use crate::Made;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{given, loops_of};
use crate::face::Bound;
use crate::prism::check;

impl From<IsoFaceError> for MakeError {
    fn from(e: IsoFaceError) -> Self {
        match e {
            IsoFaceError::UvBox { u, v } => Self::Refused(Refusal::UvBox { u, v }),
            IsoFaceError::MeetsItself => Self::Unsupported(Unsupported::NurbsFace),
            IsoFaceError::Curve(e) => Self::Defect(Defect::Curve(e)),
            IsoFaceError::Surface(e) => Self::Defect(Defect::Surface(e)),
            IsoFaceError::Full(e) => Self::Full(e),
            IsoFaceError::Finish(c) => Self::Defect(Defect::Finish(c)),
            IsoFaceError::Oblique(e) => Self::Unsupported(Unsupported::ObliqueTrim(e)),
            _ => Self::Defect(Defect::Interval),
        }
    }
}

/// The sheet of one face on the B-spline `surface`, over its whole domain or inside `trim`.
///
/// The front is the side of the surface's normal. Every edge is an exact iso-curve of the
/// surface and every pcurve a line in uv ([`face`](crate::face) on a
/// [`Surface::Nurbs`], with the surface's own domain for the box when there is no trim).
///
/// # Errors
///
/// As [`face`](crate::face) on a NURBS surface: [`Refusal::UvBox`] for a trim past the
/// domain, [`Unsupported::Segment`] for a trim with an arc, [`Unsupported::ObliqueTrim`]
/// for an oblique segment whose restriction cannot be formed (a knot where the surface is
/// not continuous, the limits, or the caller's budget spent: kind
/// [`ErrorKind::Exhausted`](scx_num::error::ErrorKind::Exhausted)), and
/// [`Unsupported::NurbsFace`] for a boundary that meets itself (the whole domain of a closed
/// surface) or that no knot insertion reaches.
pub fn nurbs_sheet(
    surface: NurbsSurface<3>,
    trim: Option<&Bound>,
    cx: &mut Cx<'_>,
) -> Result<Made<FaceId>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let whole = Bound::Box(surface.domain());
    let bound = trim.unwrap_or(&whole);
    let nurbs = Arc::new(surface).with_smooth_periods();
    nurbs_face(
        &Surface::Nurbs(Arc::clone(&nurbs)),
        &nurbs,
        bound,
        &mut cx.budget(),
        *doc,
    )
}

/// [`nurbs_sheet`] on the plane of `surface` where its whole control hull is proved to lie in
/// one (SolidCraft's `nurbs_region_sheet_with_planar_support`): the face is a plane face,
/// its edges the exact pieces of the net [`nurbs_sheet`] writes, each pcurve its edge's curve
/// projected into the plane on the edge's own knots and weights
/// ([`scx_brep::iso_face::plane_sheet`]). The surface's own map from uv is not kept: a
/// plane face is parametrised by its frame. Decided up front from the net: a net not proved
/// planar, one closed in a parameter, or a trim with a side the net collapses to a point
/// is written by [`nurbs_sheet`] on the net itself.
///
/// # Errors
///
/// As [`nurbs_sheet`].
pub fn nurbs_sheet_on_plane(
    surface: NurbsSurface<3>,
    trim: Option<&Bound>,
    cx: &mut Cx<'_>,
) -> Result<Made<FaceId>, MakeError> {
    if let Some(sheet) = planar_sheet(&surface, trim, cx)? {
        return Ok(sheet);
    }
    let doc = *cx.doc;
    let whole = Bound::Box(surface.domain());
    let nurbs = Arc::new(surface).with_smooth_periods();
    nurbs_face(
        &Surface::Nurbs(Arc::clone(&nurbs)),
        &nurbs,
        trim.unwrap_or(&whole),
        &mut cx.budget(),
        doc,
    )
}

/// The plane face of [`nurbs_sheet_on_plane`] where the net is proved planar, else `None`
/// (nothing built).
pub(crate) fn planar_sheet(
    surface: &NurbsSurface<3>,
    trim: Option<&Bound>,
    cx: &mut Cx<'_>,
) -> Result<Option<Made<FaceId>>, MakeError> {
    let doc = *cx.doc;
    cx.stop.check()?;
    let whole = Bound::Box(surface.domain());
    let bound = trim.unwrap_or(&whole);
    let mut budget = cx.budget();
    Ok(plane_sheet(surface, loops(bound, doc)?, &mut budget, doc)?
        .map(|(body, faces)| Made { body, faces }))
}

/// The surface of a face on `nurbs`: periodic in each direction its ends are proved one curve
/// in and join smoothly ([`NurbsSurface::with_smooth_periods`]), as an analytic kind's is. A
/// face of a piece of a closed surface then joins the piece across the cut, whose pcurves are a
/// period away.
pub(crate) fn face_surface(nurbs: Arc<NurbsSurface<3>>) -> Surface {
    Surface::Nurbs(nurbs.with_smooth_periods())
}

/// The face of the NURBS `surface` inside `bound`, as a sheet.
pub(crate) fn nurbs_face(
    surface: &Surface,
    nurbs: &NurbsSurface<3>,
    bound: &Bound,
    budget: &mut Budget,
    doc: Document,
) -> Result<Made<FaceId>, MakeError> {
    let boxed = matches!(bound, Bound::Box(_));
    let (body, faces) = iso_sheet(surface, nurbs, loops(bound, doc)?, boxed, budget, doc)?;
    Ok(Made { body, faces })
}

/// The face of the procedural `surface` inside `bound`, as a sheet, written on its exact
/// NURBS image over the bound's hull ([`Surface::to_nurbs`], the same uv) and carrying that
/// image, as the split tool's sheet does (scx-boolean's `iso_tool`) and as the pin's swept
/// split strip is its rational Bezier patch (`kernel-solidcore` `splitface::extruded`).
///
/// # Errors
///
/// [`Refusal::UvBox`] for a bound past the surface's domain or empty;
/// [`Unsupported::FittedSurface`] for a kind whose net is a fit (no exact image); otherwise
/// as [`nurbs_face`].
pub(crate) fn procedural_face(
    surface: &Surface,
    bound: &Bound,
    budget: &mut Budget,
    doc: Document,
) -> Result<Made<FaceId>, MakeError> {
    let loops = loops(bound, doc)?;
    let hull = Extent2d::hull(loops.iter().flatten().flatten().copied())
        .ok_or(MakeError::Defect(Defect::Interval))?;
    let (hu, hv) = (hull.x_interval(), hull.y_interval());
    let image = surface.to_nurbs(&hull).map_err(|e| match e {
        SurfaceError::OutsideDomain { .. } | SurfaceError::EmptyExtent { .. } => {
            MakeError::Refused(Refusal::UvBox {
                u: [hu.min(), hu.max()],
                v: [hv.min(), hv.max()],
            })
        }
        SurfaceError::Procedural(ProceduralError::Inexact { .. }) => {
            MakeError::Unsupported(Unsupported::FittedSurface)
        }
        e => MakeError::Defect(Defect::Surface(e)),
    })?;
    let image = Arc::new(image);
    let boxed = matches!(bound, Bound::Box(_));
    let (body, faces) = iso_sheet(
        &face_surface(Arc::clone(&image)),
        &image,
        loops,
        boxed,
        budget,
        doc,
    )?;
    Ok(Made { body, faces })
}

/// The loops of `bound`: the box's one, or the region's, every segment a line.
fn loops(bound: &Bound, doc: Document) -> Result<Loops, MakeError> {
    Ok(match bound {
        Bound::Box(b) => box_loops(b)?,
        Bound::Region(r) => {
            check(core::slice::from_ref(r), doc.resolution())?;
            r.stands_unrounded()?;
            let mut loops: Loops = Vec::new();
            for (l, turned, in_loop) in loops_of(r) {
                let n = l.segments().len();
                let mut segs = Vec::with_capacity(n);
                for (i, s) in l.segments().iter().enumerate() {
                    let at = given(in_loop, turned, n, i);
                    let Segment::Line { start, end } = *s else {
                        return Err(MakeError::Unsupported(Unsupported::Segment(at)));
                    };
                    segs.push([start, end]);
                }
                loops.push(segs);
            }
            loops
        }
    })
}
