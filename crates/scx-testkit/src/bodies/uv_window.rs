// Written for solidcorex. Apache-2.0.
//! A sheet on a cylinder trimmed to a rectangle of its uv, for tests of what a face's boundary tells beside
//! a side that is not its surface's own end.

use scx_brep::{
    Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId, ShellRecord,
    UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_surface::{Cylinder, Surface};

use super::{GenError, Result};

/// The width of [`uv_window`], short enough for the chord across it to be the arc to a micrometre or two.
const WIDE: f64 = 1.0 / 256.0;

/// The sheet of width 1/256 along `u` from `u0` on the cylinder of radius 1 about z, from 0 to 1 along `v`, each
/// side a line of the uv to the last bit; not finished; and its face. Its edges below and above are chords of the
/// cylinder.
///
/// # Errors
///
/// A part the draft refuses.
pub fn uv_window(u0: f64) -> Result<(Draft, FaceId)> {
    let (u1, v0, v1) = (u0 + WIDE, 0.0, 1.0);
    let one = Length::from_mm(1.0);
    let surface = Surface::Cylinder(Cylinder::new(Frame::WORLD, one, Sense::Forward)?);
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let mut vertex =
        |u: f64, v: f64| d.add_vertex(VertexRecord::new(surface.point(Point2::new(u, v))));
    let [a, b, c, e] = [
        vertex(u0, v0)?,
        vertex(u1, v0)?,
        vertex(u1, v1)?,
        vertex(u0, v1)?,
    ];
    let span = |lo: f64, hi: f64| Extent1d::new(lo, hi).ok_or(GenError::Degenerate("side"));
    // each edge runs by the uv coordinate along it
    let up = |u: f64| -> Result<_> {
        let foot = surface.point(Point2::new(u, 0.0));
        let trim = Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0))?;
        Ok((Line::new(foot, Vec3::Z)?, trim, span(v0, v1)?))
    };
    let across = |v: f64| -> Result<_> {
        let [p, q] = [u0, u1].map(|u| surface.point(Point2::new(u, v)));
        let along = (q - p) * (1.0 / WIDE);
        let trim = Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0))?;
        Ok((Line::new(p - along * u0, along)?, trim, span(u0, u1)?))
    };
    let sides = [
        (across(v0)?, [a, b], Sense::Forward),
        (up(u1)?, [b, c], Sense::Forward),
        (across(v1)?, [e, c], Sense::Reversed),
        (up(u0)?, [a, e], Sense::Reversed),
    ];
    let mut uses = Vec::with_capacity(4);
    for ((line, trim, interval), ends, sense) in sides {
        let curve = Curve::Line(line);
        let edge = d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))?;
        let trim = UseGeom::Pcurve {
            curve: Curve2::Line(trim),
            interval,
        };
        uses.push(EdgeUse::new(edge, sense, trim));
    }
    let face = d.add_face(FaceRecord::new(
        surface,
        [outside, outside],
        vec![LoopRecord::new(uses)],
    ))?;
    Ok((d, face))
}
