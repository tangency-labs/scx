// Written for solidcorex. Apache-2.0.
//! The order-2 fill's patches as one sheet, sharing their sides.
//!
//! Setback patch `m` runs from its round's section at `u = 0` to the interior at `u = 1`, and
//! along `v` from face `m` to face `m + 1`. At `u = 1` it meets interior part `m` up to its
//! middle and part `m + 1` past it. Part `m` has the centre at `(0, 0)`, the middles of
//! patches `m` and `m - 1` at `(1, 0)` and `(0, 1)`, and face `m`'s base point at `(1, 1)`.

use std::sync::Arc;

use scx_brep::Document;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_make::{Defect, MakeError, PatchError};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::fill::{FillError, defect};

/// The fill's sheet.
pub(crate) struct FillSheet {
    pub body: Brep,
    /// The setback patches' faces, then the interior parts'.
    pub faces: Vec<FaceId>,
    /// For each side of the hole its edges: side `2 m` section `m`'s one; side `2 m + 1` the
    /// two halves of the spring curve after it, on face `m + 1`.
    pub rims: Vec<Vec<EdgeId>>,
}

/// One setback patch's vertices and edges, and those of the interior beside it.
struct Corner {
    /// Along `u = 0`, `v = 0` and `v = 1`.
    section: EdgeId,
    low: EdgeId,
    high: EdgeId,
    /// Along `u = 1`, from the base to the middle and from there to the next base.
    inner: [EdgeId; 2],
    /// From the centre to the middle.
    spoke: EdgeId,
}

/// The sheet of the fill's surfaces, the setback patches then the interior parts. Where the
/// fill owes a proof (`owed`), its spokes, the edges inside it, record it. A patch whose
/// section is one point (a sharp edge's end, row `PF8521`) has a collapsed edge there.
pub(crate) fn sheet(
    surfaces: &[NurbsSurface<3>],
    doc: Document,
    owed: Option<Owed>,
) -> Result<FillSheet, FillError> {
    use Sense::{Forward, Reversed};
    let n = surfaces.len() / 2;
    let (patches, parts) = surfaces.split_at(n);
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(make)?;
    let vertex = |draft: &mut Draft, s: &NurbsSurface<3>, u: usize, v: f64| {
        // a patch's corner is its net's; a middle is a point of its interior side
        let side = iso(s, ParamAxis::U, if u == 0 { 0.0 } else { 1.0 })?;
        draft
            .add_vertex(VertexRecord::new(side.point(v)))
            .map_err(make)
    };
    let first = parts.first().ok_or(defect("an interior part"))?;
    let centre = vertex(&mut draft, first, 0, 0.0)?;
    let mut points = Vec::with_capacity(n);
    for s in patches {
        let start = vertex(&mut draft, s, 0, 0.0)?;
        let end = if s.one_point_exactly(ParamAxis::V, 0.0) {
            start
        } else {
            vertex(&mut draft, s, 0, 1.0)?
        };
        points.push([
            start,
            end,
            vertex(&mut draft, s, 1, 0.0)?,
            vertex(&mut draft, s, 1, 0.5)?,
        ]);
    }
    let mut corners = Vec::with_capacity(n);
    for (m, ((s, part), &[start, end, base, middle])) in
        patches.iter().zip(parts).zip(&points).enumerate()
    {
        let &[_, _, next, _] = points
            .get((m + 1) % n)
            .ok_or(defect("a fill's base point"))?;
        let point = if start == end {
            let at = EdgeGeom::new(EdgeShape::Collapsed, [start, end]);
            Some(draft.add_edge(at).map_err(make)?)
        } else {
            None
        };
        let mut edge = |curve: Curve, over: [f64; 2], ends: [VertexId; 2]| {
            let interval = Extent1d::new(over[0], over[1]).ok_or(defect("an edge's interval"))?;
            let shape = EdgeShape::Curve { curve, interval };
            draft.add_edge(EdgeGeom::new(shape, ends)).map_err(make)
        };
        let inner = iso(s, ParamAxis::U, 1.0)?;
        let section = match point {
            Some(e) => e,
            None => edge(iso(s, ParamAxis::U, 0.0)?, [0.0, 1.0], [start, end])?,
        };
        corners.push(Corner {
            section,
            low: edge(iso(s, ParamAxis::V, 0.0)?, [0.0, 1.0], [start, base])?,
            high: edge(iso(s, ParamAxis::V, 1.0)?, [0.0, 1.0], [end, next])?,
            inner: [
                edge(inner.clone(), [0.0, 0.5], [base, middle])?,
                edge(inner, [0.5, 1.0], [middle, next])?,
            ],
            spoke: edge(iso(part, ParamAxis::V, 0.0)?, [0.0, 1.0], [centre, middle])?,
        });
    }
    if let Some(owed) = owed {
        // a spoke is a part's own parameter line: exact, but for the proof owed
        let acc = Accuracy::new(Length::from_mm(f64::EPSILON));
        let record = Arc::new(Recorded {
            acc: acc.ok_or(defect("an exact edge's accuracy"))?,
            basis: Basis::Sampled { owed },
        });
        for c in &corners {
            let geom = draft.edge_mut(c.spoke).ok_or(defect("a spoke"))?;
            geom.accuracy = Some(Arc::clone(&record));
        }
    }
    let mut face = |s: &NurbsSurface<3>, uses: Vec<EdgeUse>| {
        let surface = Surface::Nurbs(Arc::new(s.clone()));
        let record = FaceRecord::new(surface, [shell, shell], vec![LoopRecord::new(uses)]);
        draft.add_face(record).map_err(make)
    };
    let (all, low, high) = ([0.0, 1.0], [0.0, 0.5], [0.5, 1.0]);
    let mut faces = Vec::with_capacity(2 * n);
    for (s, c) in patches.iter().zip(&corners) {
        let [a, b] = c.inner;
        let uses = vec![
            used(c.low, Forward, [0.0, 0.0], [1.0, 0.0], all)?,
            used(a, Forward, [1.0, 0.0], [0.0, 1.0], low)?,
            used(b, Forward, [1.0, 0.0], [0.0, 1.0], high)?,
            used(c.high, Reversed, [0.0, 1.0], [1.0, 0.0], all)?,
            used(c.section, Reversed, [0.0, 0.0], [0.0, 1.0], all)?,
        ];
        faces.push(face(s, uses)?);
    }
    for (m, (s, c)) in parts.iter().zip(&corners).enumerate() {
        let before = corners.get((m + n - 1) % n);
        let before = before.ok_or(defect("the patch before a part"))?;
        let uses = vec![
            used(c.spoke, Forward, [0.0, 0.0], [1.0, 0.0], all)?,
            used(c.inner[0], Reversed, [1.0, 1.0], [0.0, -2.0], low)?,
            used(before.inner[1], Reversed, [-1.0, 1.0], [2.0, 0.0], high)?,
            used(before.spoke, Reversed, [0.0, 0.0], [0.0, 1.0], all)?,
        ];
        faces.push(face(s, uses)?);
    }
    let next = corners.iter().cycle().skip(1);
    let rims = corners
        .iter()
        .zip(next)
        .flat_map(|(c, next)| [vec![c.section], vec![c.high, next.low]])
        .collect();
    let (body, _) = draft
        .finish(&doc)
        .map_err(|un| make(MakeError::Defect(Defect::Finish(un.cause))))?;
    Ok(FillSheet { body, faces, rims })
}

/// A patch's curve along one of its parameter lines.
fn iso(s: &NurbsSurface<3>, axis: ParamAxis, t: f64) -> Result<Curve, FillError> {
    let curve = s.iso(axis, t).map_err(PatchError::Surface)?;
    Ok(Curve::Nurbs(Arc::new(curve)))
}

/// A use of `edge` with the pcurve `origin + t dir`.
fn used(
    edge: EdgeId,
    sense: Sense,
    origin: [f64; 2],
    dir: [f64; 2],
    over: [f64; 2],
) -> Result<EdgeUse, FillError> {
    let line = Line2::new(Point2::from_array(origin), Vec2::from_array(dir));
    let geom = UseGeom::Pcurve {
        curve: Curve2::Line(line.map_err(|_| defect("a fill's parameter line"))?),
        interval: Extent1d::new(over[0], over[1]).ok_or(defect("a use's interval"))?,
    };
    Ok(EdgeUse::new(edge, sense, geom))
}

fn make(e: impl Into<MakeError>) -> FillError {
    FillError::Patch(PatchError::Make(e.into()))
}
