// Written for solidcorex. Apache-2.0.
//! A face whose edge beside the shared one starts away from the vertex: its loop closes there
//! through a gap piece that leaves the inner disc (module doc, "Each edge from its own end").

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use super::*;
use scx_brep::{
    Document, Draft, EdgeGeom, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId, ShellId,
    ShellRecord, VertexRecord,
};
use scx_curve::{Line, Line2};
use scx_num::frame::{Frame, Sense};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Plane;

/// Each face's side, in mm.
const L: f64 = 0.041;
/// The pair's allowance, in mm ([`balls`]).
const ALLOWED: f64 = 1e-5;
/// How steeply the second face rises across the shared edge.
const RISE: f64 = 0.083;

/// What the faces' surfaces are: planes, or the same planes as nets.
#[derive(Clone, Copy)]
enum On {
    Planes,
    Nets,
}

struct Made {
    d: Draft,
    shell: ShellId,
    on: On,
}

/// The plane of `frame` as a net, its parameters the plane's own.
fn net(frame: &Frame) -> Surface {
    let ends = [-2.0 * L, 2.0 * L];
    let knots = || KnotVector::new(1, vec![ends[0], ends[0], ends[1], ends[1]]).unwrap();
    let points = ends.into_iter().flat_map(|u| {
        ends.map(|v| {
            let p = frame.origin() + frame.x().as_vec() * u + frame.y().as_vec() * v;
            [p.x, p.y, p.z]
        })
    });
    let points = Net::new(2, 2, points.collect()).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots(), knots(), points, None).unwrap(),
    ))
}

/// An edge, whether the loop runs along it, and its trim's ends at the edge's own ends, over the
/// `xy` plane.
type Side = (EdgeId, Sense, [[f64; 2]; 2]);

impl Made {
    fn line(&mut self, [a, b]: [(VertexId, Point3); 2]) -> EdgeId {
        let curve = Curve::Line(Line::new(a.1, b.1 - a.1).unwrap());
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        self.d.add_edge(EdgeGeom::new(shape, [a.0, b.0])).unwrap()
    }

    fn vertex(&mut self, x: f64, y: f64, z: f64) -> (VertexId, Point3) {
        let p = Point3::new(x, y, z);
        (self.d.add_vertex(VertexRecord::new(p)).unwrap(), p)
    }

    /// The face of `sides` on the plane through the line `y = level`, `z = 0`, that rises by `rise`
    /// for each unit of y.
    fn face(&mut self, (level, rise): (f64, f64), sides: &[Side]) -> FaceId {
        let origin = Point3::new(0.0, level, 0.0);
        let frame = Frame::new(origin, Vec3::new(0.0, -rise, 1.0), Vec3::X).unwrap();
        let slant = fmath::hypot(1.0, rise);
        let uv = |[x, y]: [f64; 2]| Point2::new(x, (y - level) * slant);
        let uses = sides.iter().map(|&(edge, sense, [a, b])| {
            let curve = Curve2::Line(Line2::new(uv(a), uv(b) - uv(a)).unwrap());
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            EdgeUse::new(edge, sense, UseGeom::Pcurve { curve, interval })
        });
        let loops = vec![LoopRecord::new(uses.collect())];
        let on = match self.on {
            On::Planes => Surface::Plane(Plane::new(frame)),
            On::Nets => net(&frame),
        };
        let face = FaceRecord::new(on, [self.shell; 2], loops);
        self.d.add_face(face).unwrap()
    }
}

/// The ball of the body's two faces at `v` at three claims.
fn balls(body: &Brep, v: VertexId) -> [Local; 3] {
    let faces: Vec<_> = body.faces().collect();
    let [a, b] = faces[..] else { panic!() };
    let bounds = [a, b].map(|f| crate::cross::bounds(f).unwrap());
    [0.0, 1e-5, 1e-4].map(|claim| {
        local(
            &mut KeptCorners::default(),
            body,
            [a, b],
            [a.surface(), b.surface()],
            [&bounds[0], &bounds[1]],
            v,
            0.0,
            ALLOWED,
            claim,
            0.0,
            &Trims::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    })
}

/// How far from the vertex the second face's other edge starts below ([`corner`]).
const ASIDE: f64 = 1.7e-5;

/// Two faces either side of an edge along x from its vertex at the origin. The first is flat,
/// above the edge, its other edge there running back along x. The second rises through the
/// first's plane on the line `y = level`; its other edge starts at `p2`, not at the vertex, and
/// runs to the first of `round`, its corners from there to the far end of the shared edge.
fn corner(on: On, p2: [f64; 2], round: &[[f64; 2]], level: f64) -> (Brep, VertexId) {
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut m = Made { d, shell, on };
    let tip = m.vertex(0.0, 0.0, 0.0);
    let far = m.vertex(L, 0.0, 0.0);
    let shared = m.line([tip, far]);
    let mut rest = |level: f64, rise: f64, from: [f64; 2], start, round: &[[f64; 2]], end| {
        let z = |y: f64| rise * (y - level);
        let mut sides = Vec::new();
        let mut at = (start, Point3::new(from[0], from[1], z(from[1])));
        let mut uv = from;
        for &c in round {
            let next = m.vertex(c[0], c[1], z(c[1]));
            sides.push((m.line([at, next]), Sense::Forward, [uv, c]));
            (at, uv) = (next, c);
        }
        let (to, c): ((VertexId, Point3), _) = end;
        sides.push((m.line([at, to]), Sense::Forward, [uv, c]));
        sides
    };
    let mut above = vec![(shared, Sense::Forward, [[0.0, 0.0], [L, 0.0]])];
    let round_first = [[L, L], [-L, L], [-L, 0.0]];
    above.extend(rest(
        0.0,
        0.0,
        [L, 0.0],
        far.0,
        &round_first,
        (tip, [0.0; 2]),
    ));
    let mut second = rest(level, RISE, p2, tip.0, round, (far, [L, 0.0]));
    second.push((shared, Sense::Reversed, [[0.0, 0.0], [L, 0.0]]));
    m.face((0.0, 0.0), &above);
    m.face((level, RISE), &second);
    let body = m.d.finish(&Document::default()).map_err(|u| u.cause);
    (body.unwrap().0, tip.0)
}

/// The second face's other edge starts a right angle from the shared edge and runs back and down:
/// the first face keeps to `y >= 0` and the second to `y <= 0`, so they meet on their shared edge
/// alone, and the piece between the vertex and that start bounds no point of both.
#[test]
fn an_edge_that_starts_square_to_the_shared_one_leaves_its_ball() {
    for on in [On::Planes, On::Nets] {
        let round = [[-L, -L - ASIDE], [L, -L - ASIDE]];
        let (body, v) = corner(on, [0.0, -ASIDE], &round, 0.0);
        let held = balls(&body, v);
        let ball = |b: &Local| matches!(b, Local::Ball { inner, .. } if *inner <= ALLOWED);
        assert!(held.iter().any(ball), "{held:?}");
    }
}

/// The piece turned 60 degrees back over the shared edge, then lying along it, the second face's
/// other edge running up from there: the second covers the first left of it, and the two cross on
/// `y = 1.2e-5`.
/// The point of that line 3e-5 left of the vertex lies in both faces, 1.2e-5 from the nearest
/// edge of either, past the allowance: no ball may hold it.
#[test]
fn a_piece_turned_back_over_or_along_the_shared_edge_gets_no_ball() {
    let turned = [ASIDE * 0.5, ASIDE * 0.75_f64.sqrt()];
    let (across, level) = (-3e-5, 1.2e-5);
    let cases = [turned, [ASIDE, 0.0]].map(|p2| [(On::Planes, p2), (On::Nets, p2)]);
    for (on, p2) in cases.into_iter().flatten() {
        let round = [[p2[0], L], [-L, L], [-L, -L], [L, -L]];
        let (body, v) = corner(on, p2, &round, level);
        let faces: Vec<_> = body.faces().collect();
        for (f, uv) in faces.iter().zip([[across, level], [across, 0.0]]) {
            let uv = Point2::new(uv[0], uv[1]);
            let off = (f.surface().point(uv) - Point3::new(across, level, 0.0)).length();
            assert!(off < 1e-15, "{off:e}");
            assert_eq!(f.contains_uv(uv), Some(UvSide::Inside));
        }
        let nearest = body.edges().map(|e| {
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                panic!()
            };
            let (a, b) = (curve.point(0.0), curve.point(1.0));
            let (way, p) = (b - a, Point3::new(across, level, 0.0) - a);
            (p - way * (p.dot(way) / way.dot(way)).clamp(0.0, 1.0)).length()
        });
        let nearest = nearest.fold(f64::MAX, f64::min);
        assert!((nearest - level).abs() < 1e-12, "{nearest:e}");
        assert!(nearest > ALLOWED);
        for ball in balls(&body, v) {
            assert!(!matches!(ball, Local::Ball { .. }), "{ball:?}");
        }
    }
}
