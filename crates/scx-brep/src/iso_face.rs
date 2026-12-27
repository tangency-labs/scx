// Written for solidcorex. Apache-2.0.
//! The sheet of one face on a surface whose edges are all iso-lines of it, written from its
//! exact NURBS image (moved here from scx-make's `face_nurbs` so scx-boolean's split writes
//! a NURBS or procedural tool with the same writer; research 75 `MK15b`).
//!
//! Every edge is an iso-curve of the image, taken exactly by [`NurbsSurface::iso`] (knot
//! insertion to full multiplicity, no parameter moved), over the piece of it the boundary
//! segment spans; every pcurve is the segment itself, a line in uv whose parameter is the
//! iso-curve's own. So the edge and its pcurve agree by construction and the exact pcurve
//! writer, which has no closed form on a NURBS surface, is not asked. The face carries the
//! surface it is given, which is the image itself or a surface the image equals in the same
//! uv (a procedural surface's [`Surface::to_nurbs`]).
//!
//! A surface closed in one parameter (a tube) over its whole domain is made with one seam
//! edge used twice, as a cylinder's face is, its ends rings or poles (a cone's apex, a
//! sphere's); closed in both (a torus), with its two seam edges each used twice. A side the
//! surface collapses to a point (a pole, as a cone's apex or a dome's) is accepted: its two
//! ends are one vertex and the edge between them is collapsed. A boundary that meets itself
//! otherwise is [`IsoFaceError::MeetsItself`].

use std::sync::Arc;

use scx_base::union_find;
use scx_curve::{Curve, Curve2, CurveError, Line2};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::parameter_line::{self, ParameterLineError};
use scx_nurbs_surface::planar_chart::PlanarTensor;
use scx_nurbs_surface::{NurbsSurface, ParamAxis, closure};
use scx_surface::{Plane, Surface, SurfaceError};

use crate::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, FaceRecord, FinishCause,
    LoopRecord, RegionId, ShellRecord, TableFull, UseGeom, VertexId, VertexRecord,
};

/// The loops of a boundary: each a ring of segments in uv, start and end: along `u`, along
/// `v`, or oblique (a straight line in uv, its edge the surface restricted to it exactly).
pub type Loops = Vec<Vec<[Point2; 2]>>;

/// Why an iso-line sheet is not written.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum IsoFaceError {
    /// The box, or the loops' hull, is empty, not finite or past the image's domain: the
    /// caller's to change.
    UvBox {
        /// Its `u` range.
        u: [f64; 2],
        /// Its `v` range.
        v: [f64; 2],
    },
    /// The boundary meets itself (other than as a whole closed surface's), or no knot
    /// insertion reaches one of its iso-lines: not written yet.
    MeetsItself,
    /// An interval of an edge or a pcurve could not be formed: a defect.
    Interval,
    /// A pcurve line could not be formed: a defect.
    Curve(CurveError),
    /// The image could not be read (a collapse test): a defect.
    Surface(SurfaceError),
    /// A table of the draft is full.
    Full(TableFull),
    /// The sheet did not finish: a defect.
    Finish(FinishCause),
    /// An oblique segment's edge, the surface restricted to its line
    /// ([`parameter_line::extract`]), could not be formed: the line crosses a knot where the
    /// surface is not continuous, is past the limits, or the caller's budget ran out
    /// ([`ParameterLineError::Exhausted`]).
    Oblique(ParameterLineError),
    /// An edge's curve projected into the plane of a planar net ([`plane_sheet`]) is not a
    /// curve: a defect.
    PlaneCurve,
}

impl From<TableFull> for IsoFaceError {
    fn from(e: TableFull) -> Self {
        Self::Full(e)
    }
}

impl core::fmt::Display for IsoFaceError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::UvBox { u, v } => write!(
                f,
                "the uv box u {} to {}, v {} to {} is empty or past the domain",
                u[0], u[1], v[0], v[1]
            ),
            Self::MeetsItself => f.write_str("the boundary meets itself"),
            Self::Interval => f.write_str("an edge interval could not be formed"),
            Self::Curve(e) => write!(f, "a pcurve could not be formed: {e}"),
            Self::Surface(e) => write!(f, "the surface could not be read: {e}"),
            Self::Full(e) => write!(f, "{e}"),
            Self::Finish(c) => write!(f, "the sheet did not finish: {c}"),
            Self::Oblique(e) => write!(f, "an oblique trim's edge could not be formed: {e}"),
            Self::PlaneCurve => f.write_str("an edge's curve in the net's plane is not a curve"),
        }
    }
}

impl std::error::Error for IsoFaceError {}

/// The sheet of one face on `surface` bounded by `loops` (iso-lines of `nurbs`, the exact
/// NURBS image of `surface` in the same uv), front on the side of the surface's normal; its
/// body and its face. Every coordinate within rounding of an end of the domain is moved onto
/// it. Where `boxed` and the loops are the whole domain of a surface closed in a parameter,
/// the face is seamed as a tube's or a torus's (module docs).
///
/// # Errors
///
/// [`IsoFaceError::UvBox`] for loops past the domain; [`IsoFaceError::MeetsItself`] for a
/// boundary that meets itself; [`IsoFaceError::Oblique`] for an oblique segment's edge not
/// formed, its work charged to `budget` (a box has no oblique segment and charges nothing);
/// the others are defects or a full table.
pub fn iso_sheet(
    surface: &Surface,
    nurbs: &NurbsSurface<3>,
    loops: Loops,
    boxed: bool,
    budget: &mut Budget,
    doc: Document,
) -> Result<(Brep, FaceId), IsoFaceError> {
    let loops = within_domain(nurbs, loops)?;
    if let Some(made) = seamed(surface, nurbs, boxed, &loops, doc)? {
        return Ok(made);
    }
    build(surface, nurbs, &loops, None, budget, doc)
}

/// The sheet of one face bounded by `loops` on the plane of `nurbs`, where its whole control
/// hull is proved to lie in one ([`PlanarTensor::of`], read at the middle of the loops' hull;
/// SolidCraft's `nurbs_region_sheet_with_planar_support`, whose plane is solidcore-ops'
/// `face_surface::planar_tensor`). The edges are those [`iso_sheet`] writes, exact pieces of
/// the net, and each pcurve is its edge's curve projected into the plane on the edge's own
/// knots, weights and interval ([`PlanarTensor::parameter_curve`]). The plane's frame is the
/// net's at the hull's middle, its normal the net's normal there, so the front is the side
/// [`iso_sheet`]'s face has.
///
/// `None` where the net is not proved planar, or where the face would need what a plane face
/// has no place for: a side the net collapses to a point (a pole edge), or a net closed in a
/// parameter (a seam). The caller then writes the face on the net itself ([`iso_sheet`]).
///
/// # Errors
///
/// As [`iso_sheet`], and [`IsoFaceError::PlaneCurve`] (a defect).
pub fn plane_sheet(
    nurbs: &NurbsSurface<3>,
    loops: Loops,
    budget: &mut Budget,
    doc: Document,
) -> Result<Option<(Brep, FaceId)>, IsoFaceError> {
    let loops = within_domain(nurbs, loops)?;
    let zone = doc.resolution().zone().mm();
    let hull =
        Extent2d::hull(loops.iter().flatten().flatten().copied()).ok_or(IsoFaceError::Interval)?;
    let (hu, hv) = (hull.x_interval(), hull.y_interval());
    let Some(chart) = PlanarTensor::of(nurbs, [[hu.min(), hu.max()], [hv.min(), hv.max()]]) else {
        return Ok(None);
    };
    if closed(nurbs, zone) {
        return Ok(None);
    }
    for &[a, b] in loops.iter().flatten() {
        if is_pole(nurbs, a, b, zone)? {
            return Ok(None);
        }
    }
    // The plane's frame, and the chart on its own axes, so the pcurves lift onto the
    // plane the face carries to the bit of the projection.
    let normal = chart.u.as_vec().cross(chart.v.as_vec());
    let frame =
        Frame::new(chart.origin, normal, chart.u.as_vec()).ok_or(IsoFaceError::PlaneCurve)?;
    let chart = PlanarTensor {
        origin: frame.origin(),
        u: frame.x(),
        v: frame.y(),
    };
    let plane = Surface::Plane(Plane::new(frame));
    build(&plane, nurbs, &loops, Some(&chart), budget, doc).map(Some)
}

/// A use's pcurve over `interval`: the segment's `line` on the net, or the edge's `curve`
/// projected into the plane of `chart`.
fn use_geom(
    chart: Option<&PlanarTensor>,
    curve: &NurbsCurve<3>,
    line: Line2,
    interval: Extent1d,
) -> Result<UseGeom, IsoFaceError> {
    let curve = match chart {
        None => Curve2::Line(line),
        Some(c) => Curve2::Nurbs(Arc::new(
            c.parameter_curve(curve).ok_or(IsoFaceError::PlaneCurve)?,
        )),
    };
    Ok(UseGeom::Pcurve { curve, interval })
}

/// Whether `n` is closed in a parameter: the iso-curves at the two ends of its domain in `u`
/// or in `v` are one curve within `zone`, proved (as the seamed sheet reads it).
#[must_use]
pub fn closed(n: &NurbsSurface<3>, zone: f64) -> bool {
    closure::ends_within(n, ParamAxis::U, zone) || closure::ends_within(n, ParamAxis::V, zone)
}

/// The sheet of the whole domain of a surface closed in one parameter (a tube: the iso-curves
/// at the two ends of that parameter are one curve), as a cylinder's face is made: one seam
/// edge used twice, and the two ends of the other parameter each one closed edge round the
/// tube, or a collapsed edge at a pole (a cone's apex, a sphere's poles: the seam runs from
/// pole to pole). Closed in both parameters (a torus), the two ends of the other parameter
/// are one closed edge too, used twice, and the face has one vertex (the pin's
/// `CreateFaceFromSurface` shares coincident sides and drops degenerate ones). `None` when
/// the boundary is not a box (`boxed`) over the whole domain or the surface is closed in neither parameter (the
/// generic path then decides).
fn seamed(
    surface: &Surface,
    n: &NurbsSurface<3>,
    boxed: bool,
    loops: &Loops,
    doc: Document,
) -> Result<Option<(Brep, FaceId)>, IsoFaceError> {
    let zone = doc.resolution().zone().mm();
    let (true, [ring]) = (boxed, loops.as_slice()) else {
        return Ok(None);
    };
    let d = n.domain();
    let (ui, vi) = (d.x_interval(), d.y_interval());
    let whole = ring.len() == 4
        && ring
            .iter()
            .flatten()
            .all(|p| (p.x == ui.min() || p.x == ui.max()) && (p.y == vi.min() || p.y == vi.max()))
        && Extent2d::hull(ring.iter().flatten().copied())
            .is_some_and(|h| h.x_interval() == ui && h.y_interval() == vi);
    if !whole {
        return Ok(None);
    }
    // The corners first (four points): a surface closed in a parameter has its corners meet in
    // pairs, and the iso-curves (knot insertion) are read only for one that does.
    let corner = |u: f64, v: f64| surface.point(Point2::new(u, v));
    let meets = |a: Point3, b: Point3| a.distance(b) <= zone;
    let corners_u = meets(corner(ui.min(), vi.min()), corner(ui.max(), vi.min()))
        && meets(corner(ui.min(), vi.max()), corner(ui.max(), vi.max()));
    let corners_v = meets(corner(ui.min(), vi.min()), corner(ui.min(), vi.max()))
        && meets(corner(ui.max(), vi.min()), corner(ui.max(), vi.max()));
    if !(corners_u || corners_v) {
        return Ok(None);
    }
    // `u` closed: the iso-curves of `U` at the ends of `u` (the whole domain's) are one curve
    // within the zone, proved; `v` closed likewise.
    let u_closed = closure::ends_within(n, ParamAxis::U, zone);
    let v_closed = closure::ends_within(n, ParamAxis::V, zone);
    if !(u_closed || v_closed) {
        return Ok(None);
    }
    let both = u_closed && v_closed;
    // `along` runs round the tube (the closed parameter) and `across` from end to end of it.
    let (closing, around, across) = if u_closed {
        (ParamAxis::U, ui, vi)
    } else {
        (ParamAxis::V, vi, ui)
    };
    let uv = |t: f64, s: f64| {
        if u_closed {
            Point2::new(t, s)
        } else {
            Point2::new(s, t)
        }
    };
    // A pole at an end of `across` (none where both parameters close: the ends are one ring).
    let pole_at = |s: f64| {
        if both {
            Ok(false)
        } else {
            is_pole(n, uv(around.min(), s), uv(around.max(), s), zone)
        }
    };
    let poles = [pole_at(across.min())?, pole_at(across.max())?];
    let other = if u_closed { ParamAxis::V } else { ParamAxis::U };
    let mut draft = Draft::new();
    let shell = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let low = draft.add_vertex(VertexRecord::new(
        surface.point(uv(around.min(), across.min())),
    ))?;
    let high = if both {
        low
    } else {
        draft.add_vertex(VertexRecord::new(
            surface.point(uv(around.min(), across.max())),
        ))?
    };
    let defect = |e| IsoFaceError::Curve(e);
    let interval = |lo: f64, hi: f64| Extent1d::new(lo, hi).ok_or(IsoFaceError::Interval);
    let nurbs_edge = |draft: &mut Draft, axis, t: f64, range: [f64; 2], ends: [VertexId; 2]| {
        let iso = n.iso(axis, t).map_err(|_| IsoFaceError::MeetsItself)?;
        Ok::<_, IsoFaceError>(draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(iso)),
                interval: interval(range[0], range[1])?,
            },
            ends,
        ))?)
    };
    // The rings round the tube at the two ends of `across` (one ring where both close, a
    // collapsed edge at a pole), the seam across it at the start of `around`.
    let ring = |draft: &mut Draft, s: f64, at: VertexId, pole: bool| {
        if pole {
            Ok(draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [at, at]))?)
        } else {
            nurbs_edge(draft, other, s, [around.min(), around.max()], [at, at])
        }
    };
    let round_low = ring(&mut draft, across.min(), low, poles[0])?;
    let round_high = if both {
        round_low
    } else {
        ring(&mut draft, across.max(), high, poles[1])?
    };
    let seam = nurbs_edge(
        &mut draft,
        closing,
        around.min(),
        [across.min(), across.max()],
        [low, high],
    )?;
    let (ia, ic) = (
        interval(around.min(), around.max())?,
        interval(across.min(), across.max())?,
    );
    // A line in uv along the parameter `around` at `s` of `across`, or across it at `t` of `around`.
    let line_round = |s: f64| {
        let (o, dir) = if u_closed {
            (Point2::new(0.0, s), Vec2::new(1.0, 0.0))
        } else {
            (Point2::new(s, 0.0), Vec2::new(0.0, 1.0))
        };
        Line2::new(o, dir).map_err(defect)
    };
    let line_across = |t: f64| {
        let (o, dir) = if u_closed {
            (Point2::new(t, 0.0), Vec2::new(0.0, 1.0))
        } else {
            (Point2::new(0.0, t), Vec2::new(1.0, 0.0))
        };
        Line2::new(o, dir).map_err(defect)
    };
    let pcurve = |edge, sense, line, interval| {
        EdgeUse::new(
            edge,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval,
            },
        )
    };
    // Counter-clockwise in uv. For `u` closed: along the low ring, up the seam at `u = hi`, back
    // along the high ring, down the seam at `u = lo`. For `v` closed the roles of the axes swap:
    // the seam is the bottom and the rings are the sides.
    // A ring's use, or a pole's: the collapsed edge's pcurve is the side of the box the loop
    // runs along there, start to end on the unit interval (as the generic path writes it).
    let unit = interval(0.0, 1.0)?;
    let ring_use = |edge, sense, s: f64, pole: bool| {
        if !pole {
            return Ok::<_, IsoFaceError>(pcurve(edge, sense, line_round(s)?, ia));
        }
        let (a, b) = (uv(around.min(), s), uv(around.max(), s));
        let (start, end) = if sense == Sense::Forward {
            (a, b)
        } else {
            (b, a)
        };
        let line = Line2::new(start, end - start).map_err(defect)?;
        Ok(pcurve(edge, Sense::Forward, line, unit))
    };
    let [low_pole, high_pole] = poles;
    let uses = if u_closed {
        vec![
            ring_use(round_low, Sense::Forward, across.min(), low_pole)?,
            pcurve(seam, Sense::Forward, line_across(around.max())?, ic),
            ring_use(round_high, Sense::Reversed, across.max(), high_pole)?,
            pcurve(seam, Sense::Reversed, line_across(around.min())?, ic),
        ]
    } else {
        vec![
            pcurve(seam, Sense::Forward, line_across(around.min())?, ic),
            ring_use(round_high, Sense::Forward, across.max(), high_pole)?,
            pcurve(seam, Sense::Reversed, line_across(around.max())?, ic),
            ring_use(round_low, Sense::Reversed, across.min(), low_pole)?,
        ]
    };
    let face = draft.add_face(FaceRecord::new(
        surface.clone(),
        [shell, shell],
        vec![LoopRecord::new(uses)],
    ))?;
    match draft.finish(&doc) {
        Ok((body, _)) => Ok(Some((body, face))),
        Err(un) => Err(IsoFaceError::Finish(un.cause)),
    }
}

/// The one loop round the uv box `b`, counter-clockwise from its low corner.
///
/// # Errors
///
/// [`IsoFaceError::UvBox`] for a box that is empty or not finite.
pub fn box_loops(b: &Extent2d) -> Result<Loops, IsoFaceError> {
    let (ui, vi) = (b.x_interval(), b.y_interval());
    let (du, dv) = (ui.length(), vi.length());
    if !(du > 0.0 && dv > 0.0 && du.is_finite() && dv.is_finite()) {
        return Err(IsoFaceError::UvBox {
            u: [ui.min(), ui.max()],
            v: [vi.min(), vi.max()],
        });
    }
    let c = [
        Point2::new(ui.min(), vi.min()),
        Point2::new(ui.max(), vi.min()),
        Point2::new(ui.max(), vi.max()),
        Point2::new(ui.min(), vi.max()),
    ];
    Ok(vec![vec![
        [c[0], c[1]],
        [c[1], c[2]],
        [c[2], c[3]],
        [c[3], c[0]],
    ]])
}

/// Relative slack for a parameter at an end of the domain.
const SNAP: f64 = 1e-12;

/// The loops with every coordinate inside the surface's domain: one within rounding of an
/// end is moved onto it, past that is [`IsoFaceError::UvBox`].
fn within_domain(n: &NurbsSurface<3>, loops: Loops) -> Result<Loops, IsoFaceError> {
    let d = n.domain();
    let (ui, vi) = (d.x_interval(), d.y_interval());
    let all = loops.iter().flatten().flatten().copied();
    let hull = Extent2d::hull(all).ok_or(IsoFaceError::Interval)?;
    let (hu, hv) = (hull.x_interval(), hull.y_interval());
    let slack = |t: f64| SNAP * (1.0 + t.abs());
    let inside =
        |lo: f64, hi: f64, dlo: f64, dhi: f64| lo >= dlo - slack(dlo) && hi <= dhi + slack(dhi);
    if !(inside(hu.min(), hu.max(), ui.min(), ui.max())
        && inside(hv.min(), hv.max(), vi.min(), vi.max()))
    {
        return Err(IsoFaceError::UvBox {
            u: [hu.min(), hu.max()],
            v: [hv.min(), hv.max()],
        });
    }
    let snap =
        |p: Point2| Point2::new(p.x.clamp(ui.min(), ui.max()), p.y.clamp(vi.min(), vi.max()));
    Ok(loops
        .into_iter()
        .map(|l| l.into_iter().map(|[a, b]| [snap(a), snap(b)]).collect())
        .collect())
}

/// Whether the boundary segment `a` to `b` is collapsed: the iso-line it lies on, over the
/// segment's own range, lies within `zone` of one point (a pole, as a sphere's or a cone's
/// apex has), certified on the control points ([`NurbsSurface::collapsed`]).
/// Whether the segment `a` to `b` is a side the surface collapses to a point. An oblique
/// segment is not: its edge is the surface's restriction to the line, built whole.
fn is_pole(n: &NurbsSurface<3>, a: Point2, b: Point2, zone: f64) -> Result<bool, IsoFaceError> {
    if a.x != b.x && a.y != b.y {
        return Ok(false);
    }
    let (axis, range) = if a.y == b.y {
        (ParamAxis::U, [a.x, b.x])
    } else {
        (ParamAxis::V, [a.y, b.y])
    };
    n.collapsed(axis, [a.x, a.y], zone, Some(range))
        .map_err(|e| IsoFaceError::Surface(SurfaceError::Nurbs(e)))
}

/// The face on `surface` bounded by `loops`, its edges exact pieces of `n`: its pcurves the
/// segments themselves, or, given `chart`, the edges' curves in the plane `surface` is. The
/// oblique edges' work is charged to `budget`, shared by all of them (SolidCraft's
/// `nurbs_region_sheet` charges one budget across a sheet's oblique trims too; there a fixed
/// speed guard, here the caller's).
fn build(
    surface: &Surface,
    n: &NurbsSurface<3>,
    loops: &Loops,
    chart: Option<&PlanarTensor>,
    budget: &mut Budget,
    doc: Document,
) -> Result<(Brep, FaceId), IsoFaceError> {
    let zone = doc.resolution().zone().mm();
    let mut draft = Draft::new();
    let shell = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    // The vertices, one per segment start; a boundary that touches itself is refused.
    let mut points: Vec<Point3> = Vec::new();
    let mut records = Vec::with_capacity(loops.len());
    for segs in loops {
        // A pole is a side the surface collapses to a point: its two ends are one vertex and
        // the edge between them is collapsed.
        let poles = segs
            .iter()
            .map(|&[a, b]| is_pole(n, a, b, zone))
            .collect::<Result<Vec<bool>, IsoFaceError>>()?;
        let mut rep: Vec<usize> = (0..segs.len()).collect();
        for (i, _) in poles.iter().enumerate().filter(|&(_, &p)| p) {
            let (a, b) = (
                union_find::root(&mut rep, i),
                union_find::root(&mut rep, (i + 1) % segs.len()),
            );
            if let Some(slot) = rep.get_mut(a) {
                *slot = b;
            }
        }
        let mut made: Vec<(usize, VertexId)> = Vec::new();
        let mut ids = Vec::with_capacity(segs.len());
        for (i, [start, _]) in segs.iter().enumerate() {
            let r = union_find::root(&mut rep, i);
            if let Some(&(_, v)) = made.iter().find(|&&(k, _)| k == r) {
                ids.push(v);
                continue;
            }
            // On a plane face the corner is the net's point at the segment's start: the
            // plane's own uv is its frame's, not the net's.
            let p = match chart {
                None => surface.point(*start),
                Some(_) => n
                    .point([start.x, start.y], [Approach::Above; 2])
                    .map(Point3::from_array)
                    .map_err(|e| IsoFaceError::Surface(SurfaceError::Nurbs(e)))?,
            };
            if points.iter().any(|q| q.distance(p) <= zone) {
                return Err(IsoFaceError::MeetsItself);
            }
            points.push(p);
            let v = draft.add_vertex(VertexRecord::new(p))?;
            made.push((r, v));
            ids.push(v);
        }
        let mut uses = Vec::with_capacity(segs.len());
        for (i, ([start, end], &from)) in segs.iter().zip(&ids).enumerate() {
            let to = ids
                .get((i + 1) % segs.len())
                .copied()
                .ok_or(IsoFaceError::Interval)?;
            if poles.get(i).copied().unwrap_or(false) {
                let edge = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [from, to]))?;
                let line = Line2::new(*start, *end - *start).map_err(IsoFaceError::Curve)?;
                let unit = Extent1d::new(0.0, 1.0).ok_or(IsoFaceError::Interval)?;
                uses.push(EdgeUse::new(
                    edge,
                    Sense::Forward,
                    UseGeom::Pcurve {
                        curve: Curve2::Line(line),
                        interval: unit,
                    },
                ));
                continue;
            }
            // An oblique segment: the edge is the surface on the line from start to end, on
            // `[0, 1]` as the pcurve, the use forward.
            if start.x != end.x && start.y != end.y {
                let curve = parameter_line::extract(n, [start.x, start.y], [end.x, end.y], budget)
                    .map_err(IsoFaceError::Oblique)?;
                let unit = Extent1d::new(0.0, 1.0).ok_or(IsoFaceError::Interval)?;
                let line = Line2::new(*start, *end - *start).map_err(IsoFaceError::Curve)?;
                let geom = use_geom(chart, &curve, line, unit)?;
                let edge = draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(Arc::new(curve)),
                        interval: unit,
                    },
                    [from, to],
                ))?;
                uses.push(EdgeUse::new(edge, Sense::Forward, geom));
                continue;
            }
            // The edge runs up the parameter; the use runs the segment's way.
            let (sense, lo, hi, ends) = if start.x < end.x || start.y < end.y {
                (Sense::Forward, *start, *end, [from, to])
            } else {
                (Sense::Reversed, *end, *start, [to, from])
            };
            let (axis, t, range, origin, dir) = if start.y == end.y {
                (
                    ParamAxis::V,
                    start.y,
                    [lo.x, hi.x],
                    Point2::new(0.0, start.y),
                    Vec2::new(1.0, 0.0),
                )
            } else {
                (
                    ParamAxis::U,
                    start.x,
                    [lo.y, hi.y],
                    Point2::new(start.x, 0.0),
                    Vec2::new(0.0, 1.0),
                )
            };
            let iso = n.iso(axis, t).map_err(|_| IsoFaceError::MeetsItself)?;
            let interval = Extent1d::new(range[0], range[1]).ok_or(IsoFaceError::Interval)?;
            let line = Line2::new(origin, dir).map_err(IsoFaceError::Curve)?;
            let geom = use_geom(chart, &iso, line, interval)?;
            let edge = draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Nurbs(Arc::new(iso)),
                    interval,
                },
                ends,
            ))?;
            uses.push(EdgeUse::new(edge, sense, geom));
        }
        records.push(LoopRecord::new(uses));
    }
    let face = draft.add_face(FaceRecord::new(surface.clone(), [shell, shell], records))?;
    let body = match draft.finish(&doc) {
        Ok((body, _)) => body,
        Err(un) => return Err(IsoFaceError::Finish(un.cause)),
    };
    Ok((body, face))
}

impl crate::Located for IsoFaceError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Finish(c0) => c0.loci(),
            Self::UvBox { .. }
            | Self::MeetsItself
            | Self::Interval
            | Self::Curve(..)
            | Self::Surface(..)
            | Self::Full(..)
            | Self::Oblique(..)
            | Self::PlaneCurve => Vec::new(),
        }
    }
}
