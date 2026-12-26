// Written for solidcorex. Apache-2.0.
//! A prism whose walls bow off its straight outline between two heights, for tests of a wall that
//! touches another at two heights and parts from it between them.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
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

/// A corner of the outline: its place, its two vertices and the edge up between them.
type Corner = ([f64; 2], [(Point3, VertexId); 2], EdgeId);

/// `by * ((z - lo) (hi - z) / q)^2`, `q` its own largest product, so `by` halfway and level at `lo`
/// and `hi`: the control points `[along y, z]` over the heights 0 to `high` of one span of degree 4.
fn bow(high: f64, (by, [lo, hi]): (f64, [f64; 2])) -> [[f64; 2]; 5] {
    let (s, p) = (lo + hi, lo * hi);
    let half = (hi - lo) * (hi - lo) / 4.0;
    let scale = by / (half * half);
    let high2 = high * high;
    let c = [
        p * p,
        -2.0 * p * s * high,
        (2.0 * p + s * s) * high2,
        -2.0 * s * high2 * high,
        high2 * high2,
    ]
    .map(|c| c * scale);
    let [a0, a1, a2, a3, a4] = c;
    // powers of z / high to Bernstein
    let y = [
        a0,
        a0 + a1 / 4.0,
        a0 + a1 / 2.0 + a2 / 6.0,
        a0 + 0.75 * a1 + a2 / 2.0 + a3 / 4.0,
        a0 + a1 + a2 + a3 + a4,
    ];
    let mut z = 0.0;
    y.map(|y| {
        let at = [y, z * high];
        z += 0.25;
        at
    })
}

/// The prism over the counter-clockwise `outline` from the height 0 to `high`, each level section
/// moved along `y` by `by * ((z - lo) (hi - z) / q)^2`, `q` making it `by` halfway from `lo` to
/// `hi`: every wall a polynomial net, straight along the outline and bowed upwards, on the straight
/// prism's wall and level with it at `lo` and `hi`. Not finished.
///
/// # Errors
///
/// An outline or a bow a part's constructor refuses.
pub fn bowed_prism(
    outline: &[[f64; 2]],
    high: f64,
    (by, between): (f64, [f64; 2]),
    doc: &Document,
) -> Result<Draft> {
    let bow = bow(high, (by, between));
    let unit = Extent1d::new(0.0, 1.0).ok_or(GenError::Degenerate("unit interval"))?;
    let rises = || {
        let knots = [[0.0; 5], [1.0; 5]].concat();
        KnotVector::new(4, knots).map_err(bad("knots"))
    };
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let region = d.add_region(true)?;
    let inside = d.add_shell(ShellRecord::new(region))?;
    let at = |[x, y]: [f64; 2], [dy, z]: [f64; 2]| [x, y + dy, z];
    let [first, .., last] = bow;
    let mut corners: Vec<Corner> = Vec::new();
    for &p in outline {
        let mut end = |b| -> Result<_> {
            let [x, y, z] = at(p, b);
            let q = Point3::new(x, y, z);
            Ok((q, d.add_vertex(VertexRecord::new(q))?))
        };
        let ends = [end(first)?, end(last)?];
        let net = bow.iter().map(|&b| at(p, b)).collect();
        let curve = NurbsCurve::new(rises()?, net, None).map_err(bad("upright"))?;
        let shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(curve)),
            interval: unit,
        };
        let up = d.add_edge(EdgeGeom::new(shape, ends.map(|e| e.1)))?;
        corners.push((p, ends, up));
    }
    let trim = |from: [f64; 2], along: [f64; 2]| -> Result<UseGeom> {
        let [from, along] = [Vec2::from(from), Vec2::from(along)];
        Ok(UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(Point2::ORIGIN + from, along)?),
            interval: unit,
        })
    };
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let mut rims = [Vec::new(), Vec::new()];
    for (from, to) in corners.iter().zip(corners.iter().cycle().skip(1)) {
        let mut rim = |(p, v): (Point3, VertexId), (q, w): (Point3, VertexId)| -> Result<EdgeId> {
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p)?),
                interval: unit,
            };
            Ok(d.add_edge(EdgeGeom::new(shape, [v, w]))?)
        };
        let ([p0, p1], [q0, q1]) = (from.1, to.1);
        let (low, top) = (rim(p0, q0)?, rim(p1, q1)?);
        let net = [from.0, to.0]
            .iter()
            .flat_map(|&p| bow.map(|b| at(p, b)))
            .collect();
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(bad("knots"))?;
        let net = Net::new(2, bow.len(), net).map_err(bad("net"))?;
        let wall = NurbsSurface::new(along, rises()?, net, None).map_err(bad("wall"))?;
        let uses = vec![
            EdgeUse::new(low, fw, trim([0.0, 0.0], [1.0, 0.0])?),
            EdgeUse::new(to.2, fw, trim([1.0, 0.0], [0.0, 1.0])?),
            EdgeUse::new(top, rv, trim([0.0, 1.0], [1.0, 0.0])?),
            EdgeUse::new(from.2, rv, trim([0.0, 0.0], [0.0, 1.0])?),
        ];
        d.add_face(FaceRecord::new(
            Surface::Nurbs(Arc::new(wall)),
            [outside, inside],
            vec![LoopRecord::new(uses)],
        ))?;
        let [lows, tops] = &mut rims;
        lows.insert(0, (low, rv));
        tops.push((top, fw));
    }
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (uses, normal, z) in rims
        .into_iter()
        .zip([up * -1.0, up])
        .zip([0.0, high])
        .map(|((uses, normal), z)| (uses, normal, z))
    {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), normal, Vec3::new(1.0, 0.0, 0.0))
            .ok_or(GenError::Degenerate("frame"))?;
        let plane = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&plane, &[uses], doc).map_err(bad("loops"))?;
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))?;
    }
    Ok(d)
}
