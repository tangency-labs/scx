// Written for solidcorex. Apache-2.0.
//! A solid with a NURBS face whose row `u = 0` is one point, a pole of order `n` (the pin's
//! `pole_faces` `collapsed` and `quartic`), shared by the mesher's and the face queries'
//! pole tests.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
    UseGeom, VertexRecord,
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

/// A refusal of a part, named.
const fn bad<E>(what: &'static str) -> impl Fn(E) -> GenError {
    move |_| GenError::Degenerate(what)
}

/// The bodies' scale (mm), the pin's `L`.
pub const POLE_PATCH_L: f64 = 10.0;

/// The solid `0 <= z <= L`, `z^n / L^(n-1) <= x <= L`, `0 <= y <= x` (`n` the degree, 3 or
/// 4; `L` is [`POLE_PATCH_L`]): four planes and the patch `S(u, v) = L (u^n, u^n v, u)`, a
/// Bezier patch of degree `n` in `u` and 1 in `v` whose row `u = 0` is the origin. There
/// `S_u x S_v = L^2 (-u^n, 0, n u^(2n-1))`: the first term of its expansion that does not
/// vanish is of order `n`, so the limit normal is `-e_x` from every point of the row along
/// every way in, a pole of order three for `n = 3` and of order four for `n = 4`. Its volume,
/// returned with the draft, is `L^3 (1/2 - 1/(2 (2n + 1)))`. The patch is face 0.
///
/// # Errors
///
/// A degree outside `1..=` the B-spline limit, or a part the draft refuses.
pub fn pole_patch(n: usize, doc: &Document) -> Result<(Draft, f64)> {
    const L: f64 = POLE_PATCH_L;
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let r = d.add_region(true)?;
    let inside = d.add_shell(ShellRecord::new(r))?;
    let p = Point3::new;
    let mut vertex = |q: Point3| d.add_vertex(VertexRecord::new(q));
    let o = vertex(p(0.0, 0.0, 0.0))?;
    let a = vertex(p(L, 0.0, L))?;
    let b = vertex(p(L, L, L))?;
    let c = vertex(p(L, 0.0, 0.0))?;
    let dd = vertex(p(L, L, 0.0))?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(GenError::Degenerate("unit interval"))?;
    let nf = f64::from(u32::try_from(n).map_err(bad("degree"))?);
    // The patch's net: row `i` along u, at `z = i L / n`, the last at `x = L`.
    let knots = || {
        let mut k = vec![0.0; n + 1];
        k.extend(vec![1.0; n + 1]);
        KnotVector::new(n, k).map_err(bad("knots"))
    };
    let row = |i: usize, y: f64| {
        let last = i == n;
        let x = if last { L } else { 0.0 };
        let fi = f64::from(u32::try_from(i).unwrap_or(0));
        [x, if last { y } else { 0.0 }, L * fi / nf]
    };
    let mut pts = Vec::new();
    for i in 0..=n {
        pts.extend([row(i, 0.0), row(i, L)]);
    }
    let net = Net::new(n + 1, 2, pts).map_err(bad("net"))?;
    let v1 = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(bad("knots"))?;
    let patch = Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots()?, v1, net, None).map_err(bad("patch"))?,
    ));
    // Its sides v = 0 and v = 1: from the origin to `x = L`.
    let rim = |y: f64| -> Result<Curve> {
        let pts = (0..=n).map(|i| row(i, y)).collect();
        Ok(Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots()?, pts, None).map_err(bad("rim"))?,
        )))
    };
    let curve = |curve: Curve| EdgeShape::Curve {
        curve,
        interval: unit,
    };
    let line = |from: Point3, to: Point3| -> Result<EdgeShape> {
        Ok(curve(Curve::Line(Line::new(from, to - from)?)))
    };
    let mut edge = |shape: EdgeShape, ends| d.add_edge(EdgeGeom::new(shape, ends));
    let e0 = edge(curve(rim(0.0)?), [o, a])?;
    let e1 = edge(line(p(L, 0.0, L), p(L, L, L))?, [a, b])?;
    let e2 = edge(curve(rim(L)?), [o, b])?;
    let e3 = edge(EdgeShape::Collapsed, [o, o])?;
    let e4 = edge(line(p(L, 0.0, L), p(L, 0.0, 0.0))?, [a, c])?;
    let e5 = edge(line(p(L, 0.0, 0.0), p(0.0, 0.0, 0.0))?, [c, o])?;
    let e6 = edge(line(p(L, L, L), p(L, L, 0.0))?, [b, dd])?;
    let e7 = edge(line(p(L, L, 0.0), p(0.0, 0.0, 0.0))?, [dd, o])?;
    let e8 = edge(line(p(L, 0.0, 0.0), p(L, L, 0.0))?, [c, dd])?;
    // The patch's loop in its uv, counter-clockwise: v = 0, u = 1, v = 1 back, the pole.
    let seg = |from: [f64; 2], to: [f64; 2]| -> Result<UseGeom> {
        Ok(UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(
                Point2::new(from[0], from[1]),
                Vec2::new(to[0] - from[0], to[1] - from[1]),
            )?),
            interval: unit,
        })
    };
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let uses = vec![
        EdgeUse::new(e0, fw, seg([0.0, 0.0], [1.0, 0.0])?),
        EdgeUse::new(e1, fw, seg([1.0, 0.0], [1.0, 1.0])?),
        EdgeUse::new(e2, rv, seg([0.0, 1.0], [1.0, 1.0])?),
        EdgeUse::new(e3, fw, seg([0.0, 1.0], [0.0, 0.0])?),
    ];
    d.add_face(FaceRecord::new(
        patch,
        [outside, inside],
        vec![LoopRecord::new(uses)],
    ))?;
    // The planes, each counter-clockwise from outside.
    let plane = |origin: Point3, normal: Vec3, x: Vec3| -> Result<Surface> {
        Ok(Surface::Plane(Plane::new(
            Frame::new(origin, normal, x).ok_or(GenError::Degenerate("frame"))?,
        )))
    };
    let flats = [
        (
            plane(
                p(0.0, 0.0, 0.0),
                Vec3::new(0.0, -1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )?,
            vec![(e0, rv), (e5, rv), (e4, rv)],
        ),
        (
            plane(
                p(0.0, 0.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
            )?,
            vec![(e2, fw), (e6, fw), (e7, fw)],
        ),
        (
            plane(
                p(L, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )?,
            vec![(e1, rv), (e4, fw), (e8, fw), (e6, rv)],
        ),
        (
            plane(
                p(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, -1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )?,
            vec![(e5, fw), (e7, rv), (e8, rv)],
        ),
    ];
    for (surface, lp) in flats {
        let loops = d.exact_loops(&surface, &[lp], doc).map_err(bad("loops"))?;
        d.add_face(FaceRecord::new(surface, [outside, inside], loops))?;
    }
    let k = 2.0 * nf + 1.0;
    Ok((d, L * L * L * (0.5 - 0.5 / k)))
}
