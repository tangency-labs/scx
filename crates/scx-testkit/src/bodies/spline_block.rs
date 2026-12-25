// Written for solidcorex. Apache-2.0.
//! A block whose front wall stands on a planar spline, for tests of an edge against the
//! foot of a curved wall.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::{GenError, Result};

const fn bad<E>(what: &'static str) -> impl Fn(E) -> GenError {
    move |_| GenError::Degenerate(what)
}

/// A block on a spline's foot ([`spline_block`]).
pub struct SplineBlock {
    /// The body, not finished.
    pub draft: Draft,
    /// The foot of the front wall: the spline at the lower height.
    pub foot: EdgeId,
    /// The front wall.
    pub wall: FaceId,
}

/// The solid over the region between the spline of `degree`, `knots` and control points `net`,
/// which runs from its lowest `x` to its highest, and the line `y = back` behind it, from
/// `z = low` to `high`: five planes and the spline's upright wall.
///
/// # Errors
///
/// A spline its constructor refuses, or a part the draft refuses.
pub fn spline_block(
    (degree, knots): (usize, &[f64]),
    net: &[[f64; 2]],
    back: f64,
    [low, high]: [f64; 2],
    doc: &Document,
) -> Result<SplineBlock> {
    let (Some(&[x0, y0]), Some(&[x1, y1])) = (net.first(), net.last()) else {
        return Err(GenError::Degenerate("net"));
    };
    let (Some(&k0), Some(&k1)) = (knots.first(), knots.last()) else {
        return Err(GenError::Degenerate("knots"));
    };
    let over = Extent1d::new(k0, k1).ok_or(GenError::Degenerate("knots"))?;
    let knots = || KnotVector::new(degree, knots.to_vec()).map_err(bad("knots"));
    let rim = |z: f64| -> Result<Curve> {
        let at = net.iter().map(|[x, y]| [*x, *y, z]).collect();
        Ok(Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots()?, at, None).map_err(bad("rim"))?,
        )))
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or(GenError::Degenerate("unit interval"))?;
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let region = d.add_region(true)?;
    let inside = d.add_shell(ShellRecord::new(region))?;
    // counter-clockwise seen from above, from the spline's start
    let corners = [[x0, y0], [x1, y1], [x1, back], [x0, back]];
    let mut ring = |z: f64| -> Result<_> {
        let p = corners.map(|[x, y]| Point3::new(x, y, z));
        let mut v = [None; 4];
        for (slot, p) in v.iter_mut().zip(p) {
            *slot = Some(d.add_vertex(VertexRecord::new(p))?);
        }
        let [Some(a), Some(b), Some(c), Some(e)] = v else {
            return Err(GenError::Degenerate("ring"));
        };
        Ok((p, [a, b, c, e]))
    };
    let (pl, vl) = ring(low)?;
    let (ph, vh) = ring(high)?;
    let mut line = |p: Point3, q: Point3, ends| -> Result<EdgeId> {
        let curve = Curve::Line(Line::new(p, q - p)?);
        let shape = EdgeShape::Curve {
            curve,
            interval: unit,
        };
        Ok(d.add_edge(EdgeGeom::new(shape, ends))?)
    };
    let mut sides = |[_, p1, p2, p3]: [Point3; 4], [v0, v1, v2, v3]: [_; 4], p0: Point3| {
        Ok::<_, GenError>([
            line(p1, p2, [v1, v2])?,
            line(p2, p3, [v2, v3])?,
            line(p3, p0, [v3, v0])?,
        ])
    };
    let [l1, l2, l3] = sides(pl, vl, pl[0])?;
    let [h1, h2, h3] = sides(ph, vh, ph[0])?;
    let mut up = [None; 4];
    for (slot, ((p, q), ends)) in up
        .iter_mut()
        .zip(pl.into_iter().zip(ph).zip(vl.into_iter().zip(vh)))
    {
        *slot = Some(line(p, q, [ends.0, ends.1])?);
    }
    let [Some(u0), Some(u1), Some(u2), Some(u3)] = up else {
        return Err(GenError::Degenerate("uprights"));
    };
    let mut spline = |z: f64, [a, b, ..]: [_; 4]| -> Result<EdgeId> {
        let shape = EdgeShape::Curve {
            curve: rim(z)?,
            interval: over,
        };
        Ok(d.add_edge(EdgeGeom::new(shape, [a, b]))?)
    };
    let (l0, h0) = (spline(low, vl)?, spline(high, vh)?);
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    // the wall, `u` along the spline and `v` up: its normal is to the right of the spline
    let rows = net
        .iter()
        .flat_map(|[x, y]| [[*x, *y, low], [*x, *y, high]])
        .collect();
    let rows = Net::new(net.len(), 2, rows).map_err(bad("net"))?;
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(bad("knots"))?;
    let front = Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots()?, v, rows, None).map_err(bad("wall"))?,
    ));
    let trim = |from: [f64; 2], along: [f64; 2], interval| -> Result<UseGeom> {
        Ok(UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(
                Point2::new(from[0], from[1]),
                Vec2::new(along[0], along[1]),
            )?),
            interval,
        })
    };
    let uses = vec![
        EdgeUse::new(l0, fw, trim([0.0, 0.0], [1.0, 0.0], over)?),
        EdgeUse::new(u1, fw, trim([over.max(), 0.0], [0.0, 1.0], unit)?),
        EdgeUse::new(h0, rv, trim([0.0, 1.0], [1.0, 0.0], over)?),
        EdgeUse::new(u0, rv, trim([over.min(), 0.0], [0.0, 1.0], unit)?),
    ];
    let wall = d.add_face(FaceRecord::new(
        front,
        [outside, inside],
        vec![LoopRecord::new(uses)],
    ))?;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let [_, right, behind, left] = pl;
    let flats = [
        (right, x, y, vec![(l1, fw), (u2, fw), (h1, rv), (u1, rv)]),
        (behind, y, x, vec![(l2, fw), (u3, fw), (h2, rv), (u2, rv)]),
        (
            left,
            x * -1.0,
            y,
            vec![(l3, fw), (u0, fw), (h3, rv), (u3, rv)],
        ),
        (
            left,
            z * -1.0,
            x,
            vec![(l3, rv), (l2, rv), (l1, rv), (l0, rv)],
        ),
        (ph[3], z, x, vec![(h0, fw), (h1, fw), (h2, fw), (h3, fw)]),
    ];
    for (at, normal, along, uses) in flats {
        let frame = Frame::new(at, normal, along).ok_or(GenError::Degenerate("frame"))?;
        let plane = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&plane, &[uses], doc).map_err(bad("loops"))?;
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))?;
    }
    Ok(SplineBlock {
        draft: d,
        foot: l0,
        wall,
    })
}
