// Written for solidcorex. Apache-2.0.
//! [`planar`]: the 2-D Boolean of two coplanar sheets (research 75 §7 BO17).
//!
//! Each operand is read as regions on `scx-planar`: one [`Region`] per face, in the plane of
//! `a`'s first face (the result's front looks along that plane's normal). The operation is
//! the arrangement of the two boundaries, with no 3-D intersection stage:
//!
//! 1. **Atoms.** Every loop segment becomes pieces of a quarter turn or less (a line is one,
//!    an arc or a circle several), each with its exact conic form for `scx_planar::crossings`.
//! 2. **Cuts.** Every pair of atoms whose boxes meet is crossed; each meet, and the two ends
//!    of each shared stretch, cuts both atoms. Points within the resolution of each other
//!    are one vertex, and an operand's own ends are the vertices they sit at.
//! 3. **Sides.** The pieces between cuts are grouped where two lie on one curve. Each group
//!    knows, for each operand, the faces on its left and on its right: from the operand's own
//!    uses of it (a region's loops run with its material on the left), or, where only the
//!    other operand has it, the faces that contain it.
//! 4. **Select.** The operation picks the groups with the result on one side only, directed
//!    so it is on the left; every other group is interior or outside and dropped.
//! 5. **Loops and regions.** The kept pieces are traced into loops (at a vertex where
//!    several leave, the first met turning clockwise from the way back, ties broken by
//!    curvature), consecutive pieces on one line or circle joined where nothing else meets,
//!    and each outer loop takes the holes inside it as a [`Region`].
//! 6. **Faces.** Each region is a planar face of a sheet in `a`'s plane, its loops given
//!    exact pcurves by the draft ([`Draft::exact_loops`]); lineage names the faces of each
//!    operand that lie on its left.
//!
//! Nothing the operands do not already say is decided by a tolerance but the resolution
//! (vertex clustering and the planarity of the faces read); a tangent direction tie at a
//! vertex (two kept pieces leaving at one angle) falls to curvature.

use core::f64::consts::TAU;
use std::collections::BTreeMap;

use scx_base::union_find;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceRecord,
    FaceSide, Origin, RegionId, ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::key_bits;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{
    Region, RegionBooleanError, RegionOp, Segment, boolean_chorded, edge_segment, edge_segments,
};
use scx_surface::{Plane, Surface};

use crate::boolean::{BooleanOp, NoItems};
use crate::error::{BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::Side;

#[cfg(test)]
mod tests;

/// The operation of a planar Boolean ([`planar`]): the three of [`BooleanOp`], and the pin's
/// two planar-only ones (its `Boolean2d`, PF1301).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PlanarOp {
    /// What either covers.
    Union,
    /// What `a` covers and `b` does not.
    Subtract,
    /// What both cover.
    Intersect,
    /// What exactly one covers: one face for each region of the two differences, which are
    /// one face where they meet along a stretch (the pin's `ExclusiveOr`, stitched).
    ExclusiveOr,
    /// Everything either covers, one face for each cell of the two arrangements: a cell is
    /// where the same faces of each operand cover, and two cells meeting along a stretch
    /// share its edge (the pin's `Merge`, which keeps every face and leaves the edges
    /// between them unstitched: here they are one edge, the faces one shell). Lineage names
    /// the faces of each operand covering each cell.
    Merge,
}

impl From<BooleanOp> for PlanarOp {
    fn from(op: BooleanOp) -> Self {
        match op {
            BooleanOp::Union => Self::Union,
            BooleanOp::Subtract => Self::Subtract,
            BooleanOp::Intersect => Self::Intersect,
        }
    }
}

/// The Boolean `op` of the coplanar sheets `a` and `b`, as one sheet of planar faces built
/// from a new draft: its faces lie in the plane of `a`'s first face (of `b`'s when `a` has
/// none), front along that face's normal, each with exact pcurves.
///
/// Both operands are read as sets of regions: every face must be a plane within the
/// resolution of the reference plane, bounded by lines, circular arcs and free-form edges
/// read exactly as one of those or as one cubic span ([`edge_segment`]), and a face's loops
/// must form a [`Region`] there. Faces of one operand may share edges (their union is then
/// what the operand covers). An empty answer (an intersection of sheets that do not
/// overlap, say) is a body with no faces. Lineage names, for each result face, the faces of
/// each operand that lie on its boundary's left.
///
/// A cubic is cut as chords and put back exact ([`boolean_chorded`], the pin's "sample, cut,
/// restore exact"); each stretch of it in the answer is an edge on the operand's own curve
/// over that stretch, and every edge of a face whose region came through chords is
/// recorded [`Basis::Sampled`] owing [`Owed::ChordArrangement`](scx_num::cert::Owed). An
/// answer from lines and arcs alone is exact.
///
/// # Errors
///
/// - [`BooleanRefusal::OtherDocument`] for an operand finished under another resolution
///   than `cx.doc`'s.
/// - [`BooleanRefusal::NotCoplanarSheet`] for a face that is not a plane in the reference
///   plane, and [`BooleanRefusal::BadProfile`] for a face whose loops are no region there.
/// - [`BooleanUnsupported::PlanarEdge`] for an edge that is not a line or a circle, or a
///   free-form edge not read exactly as a line, an arc or one cubic span (an ellipse arc
///   too: the sheet builds no ellipse edge).
/// - [`BooleanUnsupported::PlanarUndecided`] where the certified crossings or a point test
///   cannot settle a meet within the resolution, or where the result's loops are no region
///   (a hole touching its outer loop at a point).
/// - [`BooleanError::Exhausted`], [`BooleanError::Cancelled`], and [`BooleanError::Defect`]
///   when the result's draft does not finish.
pub fn planar(
    a: &Brep,
    b: &Brep,
    op: impl Into<PlanarOp>,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let op = op.into();
    let res = cx.doc.resolution();
    for (side, body) in Side::BOTH.into_iter().zip([a, b]) {
        if body.resolution() != res {
            return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
                operand: side.operand(),
            }));
        }
    }
    let mut budget = cx.budget();
    let frame = reference(a, b).unwrap_or(Frame::WORLD);
    let sides = Pair {
        a: read(a, Side::A, &frame, res)?,
        b: read(b, Side::B, &frame, res)?,
    };
    let regions = overlay(&sides, op, res, &mut budget, cx.stop)?;
    let cubics = operand_cubics(&sides, &Pair { a, b }, &frame);
    let (body, changes) = sheet(&regions, &sides, &cubics, &frame, &[a, b], *cx.doc)?;
    Ok(Done::new(body, changes, Report::empty(budget.used())))
}

// ---------------------------------------------------------------------------------------
// Reading the operands.

/// One face of an operand as a region in the reference plane.
struct Piece {
    face: FaceId,
    region: Region,
    /// Each use's edge with the segment it reads as.
    edges: Vec<(EdgeId, Segment)>,
}

/// The plane of the first face of `a`, else of `b`: the frame of the first plane found.
fn reference(a: &Brep, b: &Brep) -> Option<Frame> {
    [a, b].into_iter().find_map(|body| {
        body.faces().find_map(|f| match f.surface() {
            Surface::Plane(p) => Some(*p.frame()),
            _ => None,
        })
    })
}

/// `p` in the frame's plane: its coordinates and its height above.
pub(crate) fn local(frame: &Frame, p: Point3) -> (Point2, f64) {
    let d = p - frame.origin();
    (
        Point2::new(d.dot(*frame.x()), d.dot(*frame.y())),
        d.dot(*frame.z()),
    )
}

fn read(
    body: &Brep,
    side: Side,
    frame: &Frame,
    res: Resolution,
) -> Result<Vec<Piece>, BooleanError> {
    let mut out = Vec::new();
    for face in body.faces() {
        let (region, edges) = face_region_edges(face, side, frame, res, Reads::WithCubics)?;
        out.push(Piece {
            face: face.id(),
            region,
            edges,
        });
    }
    Ok(out)
}

/// A planar face of a body lying in a plane, as [`planar_faces_on`] reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct PlanarFaceOn {
    /// The face.
    pub face: FaceId,
    /// Its outward unit normal: the side away from the body's material; `None` for a face
    /// with material on both sides or neither (a sheet's face, a face inside a solid).
    pub outward: Option<Vec3>,
    /// The face as a region of the plane's frame, holes included.
    pub region: Region,
}

/// Every planar face of `body` lying in `plane` (every vertex within `tolerance` of it, or
/// within the body's resolution zone where that is larger), with its outward normal and its
/// region in the plane's `x, y` coordinates, in the body's face order. Nothing is changed.
/// The pin's ops `planar_faces_on` (LP3-C), with its caller's tolerance (PF4606: a face
/// lying `tolerance` off the plane, as a STEP import's plate foot does, is on it).
///
/// A face off the plane by less than `tolerance` is read in the plane moved to its first
/// vertex's level, so its edges are still read within the body's zone and only the face's
/// level is taken at `tolerance`: its region is its own in the plane's `x, y` coordinates. A
/// face within `tolerance` of the plane but tilted past the zone across its extent is not
/// read as one (the pin reads it, projected; scx keeps its edges exact).
///
/// # Errors
///
/// [`BooleanUnsupported::PlanarEdge`] for an edge of such a face not read exactly as a line,
/// an arc, an ellipse arc or a cubic, or span by span as those (an edge of several free-form
/// spans, PF1479), and [`BooleanRefusal::BadProfile`] for one whose loops are no region at the
/// resolution.
pub fn planar_faces_on(
    body: &Brep,
    plane: &Plane,
    tolerance: Resolution,
) -> Result<Vec<PlanarFaceOn>, BooleanError> {
    let res = body.resolution();
    let band = tolerance.zone().max(res.zone()).mm();
    let frame = plane.frame();
    let mut out = Vec::new();
    for face in body.faces() {
        let Surface::Plane(own) = face.surface() else {
            continue;
        };
        let mut levels = face.uses().map(|u| local(frame, u.start().point()).1);
        let Some(level) = levels.next() else {
            continue;
        };
        if level.abs() > band || levels.any(|h| h.abs() > band) {
            continue;
        }
        // Within the zone the plane's own frame reads it; past it, the frame at the face's
        // level (the same `x, y`).
        let moved;
        let at = if level.abs() > res.zone().mm() {
            let Some(f) = frame.offset(level) else {
                continue;
            };
            moved = f;
            &moved
        } else {
            frame
        };
        let region = match face_region_reading(face, Side::A, at, res, Reads::WithEllipses) {
            Ok(r) => r,
            Err(BooleanError::Refused(BooleanRefusal::NotCoplanarSheet { .. })) => continue,
            Err(e) => return Err(e),
        };
        let solid = |side| face.shell(side).region().is_solid();
        let natural = *own.frame().z();
        let outward = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => Some(natural),
            (true, false) => Some(-natural),
            _ => None,
        };
        out.push(PlanarFaceOn {
            face: face.id(),
            outward,
            region,
        });
    }
    Ok(out)
}

/// The edge curves [`face_region_reading`] takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Reads {
    /// Lines, circles and the cubics a free-form edge reads as: what the planar Boolean
    /// cuts (a cubic by its chords, put back exact; its result edge the operand's curve),
    /// and what the imprint reads a plane face's boundary as (a cubic sends it to the uv
    /// route).
    WithCubics,
    /// Lines, circles and ellipses: a section's regions (an ellipse arc is a region's
    /// [`Segment::Ellipse`], a whole ellipse two of them).
    WithEllipses,
}

/// `face` of `side` as a region of the plane `frame`, each loop's uses as the curves `reads`
/// names, each in the plane within the zone.
pub(crate) fn face_region_reading(
    face: scx_brep::Face<'_>,
    side: Side,
    frame: &Frame,
    res: Resolution,
    reads: Reads,
) -> Result<Region, BooleanError> {
    face_region_edges(face, side, frame, res, reads).map(|(region, _)| region)
}

/// [`face_region_reading`] with a hole left out, filled in, where `keeps` does not hold of its
/// segments as the region would have them. A caller asks it for a place those holes do not reach.
pub(crate) fn face_region_keeping(
    face: scx_brep::Face<'_>,
    side: Side,
    frame: &Frame,
    res: Resolution,
    reads: Reads,
    keeps: &dyn Fn(&[Segment]) -> bool,
) -> Result<Region, BooleanError> {
    face_loops_edges(face, side, frame, res, reads, keeps).map(|(region, _)| region)
}

/// A face read as a region: the region, and each use's edge with the segment it reads as.
type FaceReading = (Region, Vec<(EdgeId, Segment)>);

/// [`face_region_reading`], with each use's edge and the segment it reads as.
fn face_region_edges(
    face: scx_brep::Face<'_>,
    side: Side,
    frame: &Frame,
    res: Resolution,
    reads: Reads,
) -> Result<FaceReading, BooleanError> {
    face_loops_edges(face, side, frame, res, reads, &|_| true)
}

/// [`face_region_edges`] of the outer loop and the holes `keeps` holds of.
fn face_loops_edges(
    face: scx_brep::Face<'_>,
    side: Side,
    frame: &Frame,
    res: Resolution,
    reads: Reads,
    keeps: &dyn Fn(&[Segment]) -> bool,
) -> Result<FaceReading, BooleanError> {
    let zone = res.zone().mm();
    let id = face.id();
    let off = |at| {
        BooleanError::Refused(BooleanRefusal::NotCoplanarSheet {
            operand: side.operand(),
            face: at,
        })
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Err(off(id));
    }
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    let mut edges: Vec<(EdgeId, Segment)> = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::with_capacity(lp.len());
        for u in lp.uses() {
            let (s, h) = local(frame, u.start().point());
            let (e, he) = local(frame, u.end().point());
            if h.abs() > zone || he.abs() > zone {
                return Err(off(id));
            }
            let unsupported = |edge| {
                BooleanError::Unsupported(BooleanUnsupported::PlanarEdge {
                    operand: side.operand(),
                    edge,
                })
            };
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(unsupported(edge.id()));
            };
            match curve {
                Curve::Line(_) => segs.push((edge.id(), Segment::line(s, e))),
                Curve::Circle(c) => {
                    let f = c.frame();
                    let r = c.radius().mm();
                    let (centre, hc) = local(frame, f.origin());
                    let (px, hx) = local(frame, f.origin() + *f.x() * r);
                    let (_, hy) = local(frame, f.origin() + *f.y() * r);
                    if hc.abs() > zone || hx.abs() > zone || hy.abs() > zone {
                        return Err(off(id));
                    }
                    let _ = px;
                    // Counter-clockwise about the reference z along the use.
                    let flips = [
                        c.sense() == Sense::Reversed,
                        u.sense() == Sense::Reversed,
                        f.z().dot(*frame.z()) < 0.0,
                    ];
                    let ccw = flips.into_iter().filter(|&b| b).count() % 2 == 0;
                    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                    let [e0, e1] = edge.ends();
                    let whole = e0 == e1 && interval.max() - interval.min() > TAU - 1e-9;
                    // a whole circle starts at its edge's vertex (PF1373)
                    let seg = if whole {
                        Segment::circle_seamed_at(centre, r, s, sense)
                            .ok_or_else(|| unsupported(edge.id()))?
                    } else {
                        Segment::arc(centre, s, e, sense)
                    };
                    segs.push((edge.id(), seg));
                }
                Curve::Ellipse(el) if reads == Reads::WithEllipses => {
                    let f = el.frame();
                    let (a, b) = (el.semi_x().mm(), el.semi_y().mm());
                    let (centre, hc) = local(frame, f.origin());
                    let (px, hx) = local(frame, f.origin() + *f.x() * a);
                    let (_, hy) = local(frame, f.origin() + *f.y() * b);
                    if hc.abs() > zone || hx.abs() > zone || hy.abs() > zone {
                        return Err(off(id));
                    }
                    // As a circle's: the parameter rises counter-clockwise about the frame's z
                    // when an even number of these turn it.
                    let flips = [
                        el.sense() == Sense::Reversed,
                        u.sense() == Sense::Reversed,
                        f.z().dot(*frame.z()) < 0.0,
                    ];
                    let ccw = flips.into_iter().filter(|&b| b).count() % 2 == 0;
                    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                    let major = px - centre;
                    let ratio = b / a;
                    let [e0, e1] = edge.ends();
                    if e0 == e1 && interval.max() - interval.min() > TAU - 1e-9 {
                        // a whole ellipse is two arcs, met at the point half a turn on
                        let (m, hm) = local(frame, curve.point(interval.mid()));
                        if hm.abs() > zone {
                            return Err(off(id));
                        }
                        segs.push((
                            edge.id(),
                            Segment::ellipse(centre, major, ratio, [s, m], sense),
                        ));
                        segs.push((
                            edge.id(),
                            Segment::ellipse(centre, major, ratio, [m, e], sense),
                        ));
                    } else {
                        segs.push((
                            edge.id(),
                            Segment::ellipse(centre, major, ratio, [s, e], sense),
                        ));
                    }
                }
                // A free-form edge read as the one segment it is, proved (the pin's
                // `prism::read::read_pieces`): read along the edge's curve, then turned the
                // way the use runs. A region (`WithEllipses`: the pin's sheet, section and
                // planar-face reads, `planar_pieces(.., each_span = true)`) reads an edge of
                // several spans span by span (`edge_segments`, the route chosen from the
                // span count, PF1479, PF1207). The planar Boolean reads
                // the one segment alone: it puts each cut cubic back as its edge's curve. One
                // it cannot read exactly stays refused, and so does an ellipse where only
                // cubics are read.
                Curve::Nurbs(_) => {
                    let forward = u.sense() == Sense::Forward;
                    let ends = if forward { [s, e] } else { [e, s] };
                    let read = match reads {
                        Reads::WithEllipses => edge_segments(curve, *interval, frame, ends, zone),
                        Reads::WithCubics => edge_segment(curve, *interval, frame, ends, zone)
                            .filter(|g| !matches!(g, Segment::Ellipse { .. }))
                            .map(|g| vec![g]),
                    }
                    // a hyperbola arc or a Bézier past degree 3 has no chords here yet
                    .filter(|r| {
                        r.iter()
                            .all(|g| !matches!(g, Segment::Conic { .. } | Segment::Bezier(_)))
                    })
                    .ok_or_else(|| unsupported(edge.id()))?;
                    if forward {
                        segs.extend(read.into_iter().map(|g| (edge.id(), g)));
                    } else {
                        segs.extend(read.iter().rev().map(|g| (edge.id(), g.reversed())));
                    }
                }
                _ => return Err(unsupported(edge.id())),
            }
        }
        let run: Vec<Segment> = segs.iter().map(|&(_, seg)| seg).collect();
        if loops.is_empty() || keeps(&run) {
            loops.push(run);
            edges.extend(segs);
        }
    }
    let mut it = loops.into_iter();
    let Some(outer) = it.next() else {
        return Err(off(id));
    };
    let region = Region::new_collapsing(outer, it.collect(), res).map_err(|_| {
        BooleanError::Refused(BooleanRefusal::BadProfile {
            operand: side.operand(),
            face: id,
        })
    })?;
    Ok((region, edges))
}

// ---------------------------------------------------------------------------------------
// The overlay, on scx-planar.

/// A value for each operand.
#[derive(Debug, Clone, Default)]
pub(crate) struct Pair<T> {
    pub(crate) a: T,
    pub(crate) b: T,
}

impl<T> Pair<T> {
    pub(crate) const fn get(&self, side: Side) -> &T {
        match side {
            Side::A => &self.a,
            Side::B => &self.b,
        }
    }
}

/// A result region with the faces of each operand on its boundary's left.
struct Built {
    region: Region,
    faces: Pair<Vec<usize>>,
    /// `Some` where a cubic was cut as chords and put back exact ([`boolean_chorded`]).
    basis: Option<Basis>,
}

/// The regions of `op` over the operands' faces.
fn overlay(
    sides: &Pair<Vec<Piece>>,
    op: PlanarOp,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Built>, BooleanError> {
    let op = match op {
        PlanarOp::Union => RegionOp::Union,
        PlanarOp::Subtract => RegionOp::Subtract,
        PlanarOp::Intersect => RegionOp::Intersect,
        PlanarOp::ExclusiveOr => RegionOp::ExclusiveOr,
        PlanarOp::Merge => RegionOp::Merge,
    };
    let pieces = boolean_chorded(
        &regions(&sides.a),
        &regions(&sides.b),
        op,
        res,
        budget,
        stop,
    )
    .map_err(of_region)?;
    // No face holds a loop that meets another, or itself, at one vertex.
    if pieces.iter().any(|p| !p.region.pinches().is_empty()) {
        return Err(BooleanError::Unsupported(
            BooleanUnsupported::PlanarUndecided,
        ));
    }
    Ok(pieces
        .into_iter()
        .map(|p| {
            let [a, b] = p.left;
            Built {
                region: p.region,
                faces: Pair { a, b },
                basis: p.basis,
            }
        })
        .collect())
}

/// The Boolean's error for a region Boolean's.
pub(crate) fn of_region(e: RegionBooleanError) -> BooleanError {
    match e {
        RegionBooleanError::Exhausted(x) => BooleanError::of_budget(x),
        RegionBooleanError::Stopped => BooleanError::Cancelled,
        RegionBooleanError::Undecided => {
            BooleanError::Unsupported(BooleanUnsupported::PlanarUndecided)
        }
        _ => BooleanError::Defect(crate::error::BooleanDefect::Build),
    }
}

// ---------------------------------------------------------------------------------------
// The sheet.

fn sheet(
    built: &[Built],
    sides: &Pair<Vec<Piece>>,
    cubics: &[OperandCubic],
    frame: &Frame,
    operands: &[&Brep],
    doc: Document,
) -> Result<(Brep, Changes), BooleanError> {
    let defect = || BooleanError::Defect(crate::error::BooleanDefect::Draft);
    let zone = doc.resolution().zone().mm();
    let mut draft = Draft::new();
    // A fresh draft: the operands' features left out are the result's too (PF2821).
    for body in operands {
        draft.carry(body);
    }
    let surface = Surface::Plane(Plane::new(*frame));
    let mut vertices: BTreeMap<(u64, u64), VertexId> = BTreeMap::new();
    // A stretch two faces share (a merge's cells) is one edge, both faces one shell.
    let component = components(built);
    let mut shells: BTreeMap<usize, ShellId> = BTreeMap::new();
    let mut shared: BTreeMap<Vec<u64>, (EdgeId, Sense)> = BTreeMap::new();
    for (i, b) in built.iter().enumerate() {
        let loops = core::iter::once(b.region.outer()).chain(b.region.holes());
        let mut uses_of = Vec::new();
        for l in loops {
            let mut uses = Vec::new();
            for s in l.segments() {
                let key = segment_key(s);
                if let Some(&(e, sense)) = key.as_ref().and_then(|k| shared.get(k)) {
                    // the cell across runs the stretch the other way
                    uses.push((e, flipped(sense)));
                    continue;
                }
                let (e, sense) = match *s {
                    Segment::Cubic { .. } => {
                        cubic_edge(&mut draft, &mut vertices, frame, s, cubics, zone)
                    }
                    _ => edge(&mut draft, &mut vertices, frame, s),
                }
                .ok_or_else(defect)?;
                // the chords decided the crossings: every edge of the face owes that proof
                if let Some(basis) = b.basis
                    && let Some(g) = draft.edge_mut(e)
                {
                    g.accuracy = Some(scx_brep::op::owing(basis, g.accuracy.as_deref()));
                }
                for from in sources(s, sides, zone) {
                    draft.derive(e, from).map_err(|_| defect())?;
                }
                if let Some(k) = key {
                    shared.insert(k, (e, sense));
                }
                uses.push((e, sense));
            }
            uses_of.push(uses);
        }
        let records = draft
            .exact_loops(&surface, &uses_of, &doc)
            .map_err(|_| BooleanError::Defect(crate::error::BooleanDefect::Build))?;
        // One shell for each set of faces joined along edges: the shell of a sheet is a
        // connected set of faces.
        let c = component.get(i).copied().unwrap_or(i);
        let outside = if let Some(&sh) = shells.get(&c) {
            sh
        } else {
            let sh = draft
                .add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .map_err(|_| defect())?;
            shells.insert(c, sh);
            sh
        };
        let face = draft
            .add_face(FaceRecord::new(
                surface.clone(),
                [outside, outside],
                records,
            ))
            .map_err(|_| defect())?;
        for side in Side::BOTH {
            for &f in b.faces.get(side) {
                let piece = sides.get(side).get(f).ok_or_else(defect)?;
                let from = Origin::Operand(side.operand(), Entity::Face(piece.face));
                draft.derive(face, from).map_err(|_| defect())?;
            }
        }
    }
    draft
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(crate::error::BooleanDefect::Build))
}

/// The other sense.
const fn flipped(s: Sense) -> Sense {
    match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

/// A segment's key, the same for it run either way: its kind and its exact data, run from
/// its lesser end (a circle forward), each zero the same with either sign. `None` for a kind
/// the sheet builds no edge of.
fn segment_key(s: &Segment) -> Option<Vec<u64>> {
    let bits = |p: Point2| [p.x, p.y].map(key_bits);
    let (start, end) = match *s {
        Segment::Line { start, end }
        | Segment::Arc { start, end, .. }
        | Segment::Cubic { start, end, .. } => (start, end),
        Segment::Circle { .. } => (Point2::new(0.0, 0.0), Point2::new(0.0, 0.0)),
        _ => return None,
    };
    let s = if bits(end) < bits(start) {
        s.reversed()
    } else {
        *s
    };
    let mut k = Vec::with_capacity(9);
    match s {
        Segment::Line { start, end } => {
            k.push(0);
            k.extend(bits(start));
            k.extend(bits(end));
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            k.push(1);
            k.extend(bits(centre));
            k.extend(bits(start));
            k.extend(bits(end));
            k.push(u64::from(sense == Sense::Forward));
        }
        Segment::Cubic { start, c1, c2, end } => {
            k.push(2);
            for p in [start, c1, c2, end] {
                k.extend(bits(p));
            }
        }
        Segment::Circle { centre, radius, .. } => {
            k.push(3);
            k.extend(bits(centre));
            k.push(key_bits(radius));
        }
        _ => return None,
    }
    Some(k)
}

/// For each built region, the least index of the regions it is joined to through shared
/// segments (one shell each).
fn components(built: &[Built]) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..built.len()).collect();
    let mut first: BTreeMap<Vec<u64>, usize> = BTreeMap::new();
    for (i, b) in built.iter().enumerate() {
        let loops = core::iter::once(b.region.outer()).chain(b.region.holes());
        for s in loops.flat_map(scx_planar::Loop::segments) {
            let Some(k) = segment_key(s) else { continue };
            match first.get(&k) {
                Some(&j) => {
                    union_find::join(&mut parent, i, j);
                }
                None => {
                    first.insert(k, i);
                }
            }
        }
    }
    (0..built.len())
        .map(|i| union_find::root(&mut parent, i))
        .collect()
}

/// An operand's free-form edge read as a cubic: its curve, its interval, and the cubic's
/// control points running the way the curve does (the Bernstein parameter `t` at the curve's
/// `lo + t (hi - lo)`, as [`edge_segment`] reads a polynomial span).
struct OperandCubic {
    curve: Curve,
    interval: Extent1d,
    controls: [Point2; 4],
}

/// Every operand edge the planar reading took as a cubic.
fn operand_cubics(
    sides: &Pair<Vec<Piece>>,
    bodies: &Pair<&Brep>,
    frame: &Frame,
) -> Vec<OperandCubic> {
    let mut out = Vec::new();
    for side in Side::BOTH {
        for piece in sides.get(side) {
            for &(e, seg) in &piece.edges {
                let Segment::Cubic { .. } = seg else { continue };
                let Some(edge) = bodies.get(side).edge(e) else {
                    continue;
                };
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let first = local(frame, curve.point(interval.min())).0;
                let along = if dist(first, seg.start()) <= dist(first, seg.end()) {
                    seg
                } else {
                    seg.reversed()
                };
                if let Segment::Cubic { start, c1, c2, end } = along {
                    out.push(OperandCubic {
                        curve: curve.clone(),
                        interval: *interval,
                        controls: [start, c1, c2, end],
                    });
                }
            }
        }
    }
    out
}

/// The point of the Bézier `p` at `t`, and its first and second derivatives.
fn bezier(p: &[Point2; 4], t: f64) -> (Point2, Point2, Point2) {
    let u = 1.0 - t;
    let [p0, p1, p2, p3] = *p;
    let comb = |w: [f64; 4]| {
        Point2::new(
            w[0] * p0.x + w[1] * p1.x + w[2] * p2.x + w[3] * p3.x,
            w[0] * p0.y + w[1] * p1.y + w[2] * p2.y + w[3] * p3.y,
        )
    };
    (
        comb([u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t]),
        comb([
            -3.0 * u * u,
            3.0 * u * (u - 2.0 * t),
            3.0 * t * (2.0 * u - t),
            3.0 * t * t,
        ]),
        comb([6.0 * u, 6.0 * (t - 2.0 * u), 6.0 * (u - 2.0 * t), 6.0 * t]),
    )
}

/// The Bernstein parameter of the Bézier `p` nearest `q`, when the curve passes within
/// `zone` of `q`: the nearest of 33 even samples polished by Newton on `(B - q) . B'`.
fn bezier_param(p: &[Point2; 4], q: Point2, zone: f64) -> Option<f64> {
    let samples = 32_u32;
    let mut t = (0..=samples)
        .map(|k| f64::from(k) / f64::from(samples))
        .min_by(|&a, &b| dist(bezier(p, a).0, q).total_cmp(&dist(bezier(p, b).0, q)))?;
    for _ in 0..16 {
        let (b, d1, d2) = bezier(p, t);
        let (rx, ry) = (b.x - q.x, b.y - q.y);
        let f = rx * d1.x + ry * d1.y;
        let df = d1.x * d1.x + d1.y * d1.y + rx * d2.x + ry * d2.y;
        if !(df.is_finite() && df > 0.0) {
            break;
        }
        t = (t - f / df).clamp(0.0, 1.0);
    }
    (dist(bezier(p, t).0, q) <= zone).then_some(t)
}

/// The edge of the cubic result segment `s`: the operand curve it is a piece of (its start,
/// its middle and its end within `zone` of that curve's cubic), over the stretch between
/// them, so the result carries the operand's own exact curve rather than a rebuilt one.
fn cubic_edge(
    draft: &mut Draft,
    vertices: &mut BTreeMap<(u64, u64), VertexId>,
    frame: &Frame,
    s: &Segment,
    cubics: &[OperandCubic],
    zone: f64,
) -> Option<(EdgeId, Sense)> {
    let Segment::Cubic { start, c1, c2, end } = *s else {
        return None;
    };
    let mid = bezier(&[start, c1, c2, end], 0.5).0;
    let (c, ts, te) = cubics.iter().find_map(|c| {
        let ts = bezier_param(&c.controls, start, zone)?;
        let te = bezier_param(&c.controls, end, zone)?;
        bezier_param(&c.controls, mid, zone)?;
        (ts != te).then_some((c, ts, te))
    })?;
    let (lo, hi) = (c.interval.min(), c.interval.max());
    let at = |t: f64| lo + t * (hi - lo);
    let (vs, ve) = (
        vertex(draft, vertices, frame, start)?,
        vertex(draft, vertices, frame, end)?,
    );
    let (interval, ends, sense) = if ts < te {
        (Extent1d::new(at(ts), at(te))?, [vs, ve], Sense::Forward)
    } else {
        (Extent1d::new(at(te), at(ts))?, [ve, vs], Sense::Reversed)
    };
    let shape = EdgeShape::Curve {
        curve: c.curve.clone(),
        interval,
    };
    Some((draft.add_edge(EdgeGeom::new(shape, ends)).ok()?, sense))
}

/// The operands' edges a result segment `s` lies along over more than the zone: each
/// stretch of a result's boundary is a stretch of the operands' boundaries, cut where they
/// meet and joined where nothing else does, so its edge is a piece of each edge it runs
/// along (the pin's 2-D edge history, `boolean::edge_history`, solidcraft#23414). Each
/// operand edge once, in the operands' order.
fn sources(s: &Segment, sides: &Pair<Vec<Piece>>, zone: f64) -> Vec<Origin> {
    let mut out: Vec<Origin> = Vec::new();
    for side in Side::BOTH {
        for piece in sides.get(side) {
            for &(e, ref seg) in &piece.edges {
                let from = Origin::Operand(side.operand(), Entity::Edge(e));
                if !out.contains(&from) && along(s, seg, zone) {
                    out.push(from);
                }
            }
        }
    }
    out
}

/// Whether segments `s` and `t` lie on one line or one circle (within `zone`) and share a
/// stretch longer than `zone`; for two cubics, whether `s` is a piece of `t` (its ends and
/// middle within `zone` of `t`, its ends more than `zone` apart).
fn along(s: &Segment, t: &Segment, zone: f64) -> bool {
    if let (Segment::Cubic { start, c1, c2, end }, Segment::Cubic { .. }) = (*s, *t) {
        let Segment::Cubic {
            start: a,
            c1: b,
            c2: c,
            end: d,
        } = *t
        else {
            return false;
        };
        let t = [a, b, c, d];
        let mid = bezier(&[start, c1, c2, end], 0.5).0;
        return dist(start, end) > zone
            && [start, mid, end]
                .into_iter()
                .all(|q| bezier_param(&t, q, zone).is_some());
    }
    match (line_of(s), line_of(t)) {
        (Some([p, q]), Some([a, b])) => {
            let len = dist(a, b);
            if len <= 0.0 {
                return false;
            }
            let (dx, dy) = ((b.x - a.x) / len, (b.y - a.y) / len);
            let off = |r: Point2| ((r.x - a.x) * dy - (r.y - a.y) * dx).abs();
            let at = |r: Point2| (r.x - a.x) * dx + (r.y - a.y) * dy;
            if off(p) > zone || off(q) > zone {
                return false;
            }
            let (t0, t1) = (at(p).min(at(q)), at(p).max(at(q)));
            t1.min(len) - t0.max(0.0) > zone
        }
        (None, None) => {
            let (Some((c, r, a0, w0)), Some((d, rt, a1, w1))) = (arc_of(s), arc_of(t)) else {
                return false;
            };
            if dist(c, d) > zone || (r - rt).abs() > zone {
                return false;
            }
            // The overlap of the two counter-clockwise spans, either turned by a whole turn.
            let shared: f64 = [-TAU, 0.0, TAU]
                .into_iter()
                .map(|k| ((a0 + w0).min(a1 + k + w1) - a0.max(a1 + k)).max(0.0))
                .sum();
            shared * r > zone
        }
        _ => false,
    }
}

/// A line segment's ends.
const fn line_of(s: &Segment) -> Option<[Point2; 2]> {
    match *s {
        Segment::Line { start, end } => Some([start, end]),
        _ => None,
    }
}

/// An arc's or a circle's centre, radius, and counter-clockwise span: where it starts and
/// how far it turns.
fn arc_of(s: &Segment) -> Option<(Point2, f64, f64, f64)> {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (first, last) = if sense == Sense::Forward {
                (start, end)
            } else {
                (end, start)
            };
            let r = 0.5 * (dist(centre, first) + dist(centre, last));
            Some((centre, r, angle(centre, first), turn(centre, first, last)))
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            ..
        } => {
            let from = if seam == UnitVec2::X {
                0.0
            } else {
                fmath::atan2(seam.y, seam.x)
            };
            Some((centre, radius, from, TAU))
        }
        _ => None,
    }
}

/// The place of a plane point in space.
fn place(frame: &Frame, p: Point2) -> Point3 {
    frame.origin() + (*frame.x() * p.x + *frame.y() * p.y)
}

/// The vertex at `p`: the one made there before, or a new one.
fn vertex(
    draft: &mut Draft,
    vertices: &mut BTreeMap<(u64, u64), VertexId>,
    frame: &Frame,
    p: Point2,
) -> Option<VertexId> {
    // A cubic put back keeps its own ends, so two regions can write one corner with zeros of
    // either sign.
    let key = (key_bits(p.x), key_bits(p.y));
    if let Some(&v) = vertices.get(&key) {
        return Some(v);
    }
    let v = draft.add_vertex(VertexRecord::new(place(frame, p))).ok()?;
    vertices.insert(key, v);
    Some(v)
}

/// The edge of `s` and the sense of the use that runs along it.
fn edge(
    draft: &mut Draft,
    vertices: &mut BTreeMap<(u64, u64), VertexId>,
    frame: &Frame,
    s: &Segment,
) -> Option<(EdgeId, Sense)> {
    match *s {
        Segment::Line { start, end } => {
            let (vs, ve) = (
                vertex(draft, vertices, frame, start)?,
                vertex(draft, vertices, frame, end)?,
            );
            let (p, q) = (place(frame, start), place(frame, end));
            let line = Line::new(p, q - p).ok()?;
            let unit = Extent1d::new(0.0, 1.0)?;
            let shape = EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: unit,
            };
            Some((
                draft.add_edge(EdgeGeom::new(shape, [vs, ve])).ok()?,
                Sense::Forward,
            ))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (vs, ve) = (
                vertex(draft, vertices, frame, start)?,
                vertex(draft, vertices, frame, end)?,
            );
            let (first, last) = if sense == Sense::Forward {
                (start, end)
            } else {
                (end, start)
            };
            let r = 0.5 * (dist(centre, first) + dist(centre, last));
            let sweep = turn(centre, first, last);
            let from = *frame.x() * (first.x - centre.x) + *frame.y() * (first.y - centre.y);
            let f = Frame::new(place(frame, centre), *frame.z(), from)?;
            let circle = Circle::new(f, Length::from_mm(r), Sense::Forward).ok()?;
            let interval = Extent1d::new(0.0, sweep)?;
            let ends = if sense == Sense::Forward {
                [vs, ve]
            } else {
                [ve, vs]
            };
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            };
            Some((draft.add_edge(EdgeGeom::new(shape, ends)).ok()?, sense))
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let v = vertex(draft, vertices, frame, s.start())?;
            let axis = scx_planar::seam_axis(*frame.x(), *frame.y(), seam);
            let f = Frame::new(place(frame, centre), *frame.z(), axis)?;
            let circle = Circle::new(f, Length::from_mm(radius), Sense::Forward).ok()?;
            let interval = Extent1d::new(0.0, TAU)?;
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval,
            };
            Some((draft.add_edge(EdgeGeom::new(shape, [v, v])).ok()?, sense))
        }
        _ => None,
    }
}

/// The regions of one operand's pieces.
fn regions(side: &[Piece]) -> Vec<&Region> {
    side.iter().map(|p| &p.region).collect()
}

/// The distance between two plane points.
pub(crate) fn dist(p: Point2, q: Point2) -> f64 {
    let (dx, dy) = (p.x - q.x, p.y - q.y);
    (dx * dx + dy * dy).sqrt()
}

fn angle(c: Point2, p: Point2) -> f64 {
    fmath::atan2(p.y - c.y, p.x - c.x)
}

/// The counter-clockwise turn from `a` to `b` about `c`, in `(0, 2 pi]`.
fn turn(c: Point2, a: Point2, b: Point2) -> f64 {
    let t = (angle(c, b) - angle(c, a)).rem_euclid(TAU);
    if t <= 0.0 { TAU } else { t }
}
