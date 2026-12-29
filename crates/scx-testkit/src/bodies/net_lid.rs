// Written for solidcorex. Apache-2.0.
//! A face of a spline net cut along the net's own lines, alone or closed below by a plane: a
//! lid, for tests of a face with a crease inside it; and the solid inside a closed net.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::{GenError, Result};

const fn bad<E>(what: &'static str) -> impl Fn(E) -> GenError {
    move |_| GenError::Degenerate(what)
}

/// The body of the face of `net` inside the polygon `corners` of its uv, counter-clockwise,
/// each side along `u` or along `v`, not finished; and that face. With a `floor` the outline lies
/// in its plane, which closes the solid between the two: its normal is out of the solid, as
/// `S_u x S_v` is. With none the body is a sheet.
///
/// # Errors
///
/// A side along neither direction, or a part the draft refuses.
pub fn net_lid(
    net: &NurbsSurface<3>,
    corners: &[[f64; 2]],
    floor: Option<Frame>,
    doc: &Document,
) -> Result<(Draft, FaceId)> {
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let inside = match floor {
        Some(_) => {
            let region = d.add_region(true)?;
            d.add_shell(ShellRecord::new(region))?
        }
        None => outside,
    };
    let surface = Surface::Nurbs(Arc::new(net.clone()));
    let mut vertices = Vec::new();
    for &[u, v] in corners {
        let p: Point3 = surface.point(Point2::new(u, v));
        vertices.push(d.add_vertex(VertexRecord::new(p))?);
    }
    let mut uses = Vec::new();
    let mut ring = Vec::new();
    let next = |i: usize| (i + 1) % corners.len();
    for (i, (&[u0, v0], &a)) in corners.iter().zip(&vertices).enumerate() {
        let (Some(&[u1, v1]), Some(&b)) = (corners.get(next(i)), vertices.get(next(i))) else {
            return Err(GenError::Degenerate("corners"));
        };
        // the line of the net the side lies on, and its two ends along it
        let (held, at, [from, to]) = if u0.to_bits() == u1.to_bits() {
            (ParamAxis::U, u0, [v0, v1])
        } else if v0.to_bits() == v1.to_bits() {
            (ParamAxis::V, v0, [u0, u1])
        } else {
            return Err(GenError::Degenerate("a side along neither direction"));
        };
        let (sense, ends) = if from < to {
            (Sense::Forward, [a, b])
        } else {
            (Sense::Reversed, [b, a])
        };
        let interval =
            Extent1d::new(from.min(to), from.max(to)).ok_or(GenError::Degenerate("side"))?;
        // a side round a closed net's cut runs on two copies laid as one, one across it on a line
        // of the net's own copy
        let round = match held {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let two = net.copies_about(round, 0..=1, 0);
        let own = match net.period(held) {
            Some(p) if at > net.knot_vector(held).ends().1 => at - p,
            _ => at,
        };
        let line = two.as_ref().unwrap_or(net).iso(held, own);
        let curve = Curve::Nurbs(Arc::new(line.map_err(bad("line of the net"))?));
        let edge = d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))?;
        let (origin, along) = match held {
            ParamAxis::U => (Point2::new(at, 0.0), Vec2::new(0.0, 1.0)),
            ParamAxis::V => (Point2::new(0.0, at), Vec2::new(1.0, 0.0)),
        };
        let trim = UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(origin, along)?),
            interval,
        };
        uses.push(EdgeUse::new(edge, sense, trim));
        let back = match sense {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
        ring.push((edge, back));
    }
    let lid = d.add_face(FaceRecord::new(
        surface,
        [outside, inside],
        vec![LoopRecord::new(uses)],
    ))?;
    if let Some(frame) = floor {
        ring.reverse();
        let plane = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&plane, &[ring], doc).map_err(bad("loops"))?;
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))?;
    }
    Ok((d, lid))
}

/// The solid inside a net closed round `u`, its two ends along `v` in the planes of `caps`, each
/// with its normal out of the solid; the seam is the net's own cut, one edge used twice.
/// `S_u x S_v` is out of the solid.
///
/// # Errors
///
/// A net with no line at an end, or a part the draft refuses.
pub fn net_tube(net: &NurbsSurface<3>, caps: [Frame; 2], doc: &Document) -> Result<Draft> {
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let region = d.add_region(true)?;
    let inside = d.add_shell(ShellRecord::new(region))?;
    let surface = Surface::Nurbs(Arc::new(net.clone()));
    let (l, h) = (net.domain().min(), net.domain().max());
    let mut corner = |v: f64| d.add_vertex(VertexRecord::new(surface.point(Point2::new(l.x, v))));
    let (a, b) = (corner(l.y)?, corner(h.y)?);
    let mut side = |held, at, from: f64, to: f64, ends| -> Result<_> {
        let interval = Extent1d::new(from, to).ok_or(GenError::Degenerate("side"))?;
        let line = net.iso(held, at).map_err(bad("line of the net"))?;
        let shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(line)),
            interval,
        };
        Ok((d.add_edge(EdgeGeom::new(shape, ends))?, interval))
    };
    let low = side(ParamAxis::V, l.y, l.x, h.x, [a, a])?;
    let high = side(ParamAxis::V, h.y, l.x, h.x, [b, b])?;
    let seam = side(ParamAxis::U, l.x, l.y, h.y, [a, b])?;
    let mut uses = Vec::new();
    for ((edge, interval), sense, o, along) in [
        (low, Sense::Forward, [0.0, l.y], [1.0, 0.0]),
        (seam, Sense::Forward, [h.x, 0.0], [0.0, 1.0]),
        (high, Sense::Reversed, [0.0, h.y], [1.0, 0.0]),
        (seam, Sense::Reversed, [l.x, 0.0], [0.0, 1.0]),
    ] {
        let line = Line2::new(Point2::new(o[0], o[1]), Vec2::new(along[0], along[1]))?;
        let trim = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval,
        };
        uses.push(EdgeUse::new(edge, sense, trim));
    }
    d.add_face(FaceRecord::new(
        surface,
        [outside, inside],
        vec![LoopRecord::new(uses)],
    ))?;
    for (frame, edge, sense) in [
        (caps[0], low.0, Sense::Reversed),
        (caps[1], high.0, Sense::Forward),
    ] {
        let plane = Surface::Plane(Plane::new(frame));
        let ring = vec![(edge, sense)];
        let loops = d.exact_loops(&plane, &[ring], doc).map_err(bad("loops"))?;
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))?;
    }
    Ok(d)
}
