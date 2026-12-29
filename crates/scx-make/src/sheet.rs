// Written for solidcorex. Apache-2.0.
//! The sheet of several planar regions: one planar face for each region, in the frame's
//! `x, y` plane, in one body with no solid (research 75 MK14; the pin's `sheet_of`).
//!
//! Each face is its own shell in the outside region, both of its sides in it, so a sheet
//! has area and no volume. Its front is the frame's `+z` side, and its outer loop runs
//! counter-clockwise about it. The regions follow [`prism`](crate::prism)'s rules: they must
//! not overlap, touch or cross.

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{EdgeId, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_nurbs::NurbsCurve;
use scx_planar::{LoopId, Region, Segment};
use scx_surface::{Plane, Surface};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::extrude::{Place, given, joins_in_loop, loops_of, rim};
use crate::prism::check;
use crate::sweep::skin::{LoopJoins, run_form};

/// The faces of a sheet, by region.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SheetFaces {
    /// The face of each region, in the order the regions were given.
    pub faces: Vec<FaceId>,
}

/// The sheet of `regions`, placed in `frame`'s `x, y` plane.
///
/// # Errors
///
/// - [`Refusal::NoRegions`](crate::Refusal::NoRegions) for none, and
///   [`Refusal::Resolution`](crate::Refusal::Resolution) for a region at another
///   resolution than `doc`'s.
/// - [`Unsupported::RegionsMeet`](crate::Unsupported::RegionsMeet) when two regions overlap,
///   touch or cross.
/// - [`Unsupported::Profile`](crate::Unsupported::Profile) of a
///   [`PlanarError::Pinched`](scx_planar::PlanarError::Pinched) for a region with a pinch
///   (`Region::with_pinches`), not held here yet.
/// - [`Unsupported::Segment`](crate::Unsupported::Segment) for a segment other than a line,
///   an arc, a circle, an ellipse arc or a cubic.
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
pub fn sheet(
    regions: &[Region],
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<Made<SheetFaces>, MakeError> {
    sheet_joined(regions, &[], frame, cx)
}

/// [`sheet`] with the runs of each region's loops that are one curve as one edge each:
/// `joins[r][l][i]` where segment `i` of loop `l` (outer, then holes) of region `r`, as given,
/// goes on the curve of the one before it. The edge is the run's one B-spline ([`run_form`]),
/// the curve a wall skinned over the run ends on. A missing entry joins nothing. In a loop with
/// a join asked for, a segment the region holds as several pieces is one edge too, where they run
/// on smoothly ([`scx_planar::one_wall_over_cut`]).
///
/// # Errors
///
/// As [`sheet`], and [`run_form`]'s.
pub fn sheet_joined(
    regions: &[Region],
    joins: &[Vec<LoopJoins>],
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Result<Made<SheetFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    check(regions, doc.resolution())?;
    // a pinch (`Region::with_pinches`) would be a vertex of each loop there: refused by name
    for region in regions {
        region.unpinched()?;
    }
    let place = Place::of(frame);
    let zone = doc.resolution().zone().mm();
    let plane = Frame::new(place.at(Point2::new(0.0, 0.0), 0.0), *frame.z(), *frame.x())
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let mut asm = Assembly::sheets(doc);
    let mut faces = Vec::with_capacity(regions.len());
    for (r, region) in regions.iter().enumerate() {
        cx.stop.check()?;
        let mut loops = Vec::with_capacity(1 + region.holes().len());
        for (k, (l, turned, in_loop)) in loops_of(region).enumerate() {
            let segments = l.segments();
            let n = segments.len();
            let asked = joins.get(r).and_then(|of| of.get(k)?.as_deref());
            if let Some(asked) = asked.filter(|j| j.contains(&true)) {
                // asked for by the segments given, of which the loop may hold one as pieces
                let asked = crate::pieces::joins_of_loop(l, asked);
                let joined = joins_in_loop(&asked, turned, n);
                loops.push(joined_rims(
                    &mut asm,
                    &place,
                    segments,
                    &joined,
                    (in_loop, turned),
                    (zone, cx.stop),
                )?);
                continue;
            }
            let mut vertices: Vec<VertexId> = Vec::with_capacity(n);
            for s in segments {
                cx.stop.check()?;
                vertices.push(asm.vertex(place.at(s.start(), 0.0))?);
            }
            let mut uses: Vec<(EdgeId, Sense)> = Vec::with_capacity(n);
            for (i, (s, &from)) in segments.iter().zip(&vertices).enumerate() {
                cx.stop.check()?;
                let to = vertices
                    .get((i + 1) % n)
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                uses.push(rim(
                    &mut asm,
                    &place,
                    s,
                    0.0,
                    [from, to],
                    given(in_loop, turned, n, i),
                    turned,
                )?);
            }
            loops.push(uses);
        }
        faces.push(asm.sheet_face(Surface::Plane(Plane::new(plane)), &loops)?);
    }
    Ok(Made {
        body: asm.finish()?,
        faces: SheetFaces { faces },
    })
}

/// The rims of a loop's `segments`, one for each run `joined` makes (segment `i` on the curve of
/// the one before), from the first segment that starts one.
fn joined_rims(
    asm: &mut Assembly<'_>,
    place: &Place,
    segments: &[Segment],
    joined: &[bool],
    (in_loop, turned): (LoopId, bool),
    (zone, stop): (f64, &Stop),
) -> Result<Vec<(EdgeId, Sense)>, MakeError> {
    let n = segments.len();
    let on = |i: usize| joined.get(i).copied().unwrap_or(false);
    let first = (0..n).find(|&i| !on(i)).unwrap_or(0);
    let mut runs: Vec<(usize, Vec<Segment>)> = Vec::with_capacity(n);
    for j in 0..n {
        stop.check()?;
        let i = (first + j) % n;
        let s = *segments.get(i).ok_or(MakeError::Defect(Defect::Interval))?;
        match runs.last_mut() {
            Some((_, run)) if j > 0 && on(i) => run.push(s),
            _ => runs.push((i, vec![s])),
        }
    }
    let mut vertices = Vec::with_capacity(runs.len());
    for s in runs.iter().filter_map(|(_, run)| run.first()) {
        vertices.push(asm.vertex(place.at(s.start(), 0.0))?);
    }
    let ends = vertices.iter().zip(vertices.iter().cycle().skip(1));
    let mut uses = Vec::with_capacity(runs.len());
    for ((i, run), (&from, &to)) in runs.iter().zip(ends) {
        stop.check()?;
        if let [s] = run.as_slice() {
            let at = given(in_loop, turned, n, *i);
            uses.push(rim(asm, place, s, 0.0, [from, to], at, turned)?);
            continue;
        }
        let form = run_form(run, zone)?;
        let points = form.points().iter();
        let points = points.map(|&[x, y, _]| place.at(Point2::new(x, y), 0.0).to_array());
        let weights = form.weights().map(<[f64]>::to_vec);
        let curve = NurbsCurve::new(form.knot_vector().clone(), points.collect(), weights)
            .map_err(CurveError::Nurbs)?;
        let along = curve.domain();
        let edge = asm.edge(Curve::Nurbs(Arc::new(curve)), along, [from, to])?;
        uses.push((edge, Sense::Forward));
    }
    Ok(uses)
}
