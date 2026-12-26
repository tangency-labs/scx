// Written for solidcorex. Apache-2.0.
//! Bodies for the edge-along tests (`tangent_edge`, `continuity`): made bodies and
//! extrusions from `scx-testkit`, and small sheets written through `Draft` where no made
//! body has the edge (a tilted wall, a NURBS crease, a NURBS face).
#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_bodyq::{Tangency, tangent_all_along};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Ellipse, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Surface, pcurve_of};
use scx_testkit::bodies::made::{ExtrudeFaces, Span, extrude};

pub fn doc() -> Document {
    Document::default()
}

pub fn deg(d: f64) -> f64 {
    d.to_radians()
}

/// The verdict at `angle`, unbudgeted.
pub fn tangency(body: &Brep, e: EdgeId, angle: f64) -> Tangency {
    tangent_all_along(body, e, angle, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The edges whose two fins are on `a` and `b`, in id order.
pub fn between(body: &Brep, a: FaceId, b: FaceId) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let f: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            f.len() == 2 && ((f[0] == a && f[1] == b) || (f[0] == b && f[1] == a))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The edges with both fins on one face (seams), not collapsed.
pub fn seams(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let f: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            f.len() == 2 && f[0] == f[1] && matches!(e.shape(), EdgeShape::Curve { .. })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The edge curve's interval.
pub fn span_of(body: &Brep, e: EdgeId) -> (f64, f64) {
    match body.edge(e).unwrap().shape() {
        EdgeShape::Curve { interval, .. } => (interval.min(), interval.max()),
        EdgeShape::Collapsed => panic!("collapsed"),
    }
}

fn p2(p: [f64; 2]) -> Point2 {
    Point2::new(p[0], p[1])
}

/// The polygon through `pts` extruded from 0 to `h` along z.
pub fn extrude_polygon(pts: &[[f64; 2]], h: f64) -> (Brep, ExtrudeFaces) {
    let n = pts.len();
    let segs = (0..n)
        .map(|i| Segment::line(p2(pts[i]), p2(pts[(i + 1) % n])))
        .collect();
    extruded(segs, h)
}

pub fn extruded(segs: Vec<Segment>, h: f64) -> (Brep, ExtrudeFaces) {
    let d = doc();
    let region = Region::new(segs, vec![], d.resolution()).unwrap();
    let m = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &d,
    )
    .unwrap();
    (m.body, m.faces)
}

/// A stadium (two lines and two half circles of radius 2) extruded by 3.
pub fn stadium() -> (Brep, ExtrudeFaces) {
    extruded(
        vec![
            Segment::line(p2([-6.0, 5.0]), p2([6.0, 5.0])),
            Segment::arc(
                p2([6.0, 7.0]),
                p2([6.0, 5.0]),
                p2([6.0, 9.0]),
                Sense::Forward,
            ),
            Segment::line(p2([6.0, 9.0]), p2([-6.0, 9.0])),
            Segment::arc(
                p2([-6.0, 7.0]),
                p2([-6.0, 9.0]),
                p2([-6.0, 5.0]),
                Sense::Forward,
            ),
        ],
        3.0,
    )
}

/// Two arcs tangent inside one another at `(3, 0)`: the half circle of radius 3 about the
/// origin above, the line back along the axis, the half circle of radius 2 about `(1, 0)`
/// below; extruded by 2.
pub fn nested_arcs() -> (Brep, ExtrudeFaces) {
    extruded(
        vec![
            Segment::arc(
                p2([0.0, 0.0]),
                p2([3.0, 0.0]),
                p2([-3.0, 0.0]),
                Sense::Forward,
            ),
            Segment::line(p2([-3.0, 0.0]), p2([-1.0, 0.0])),
            Segment::arc(
                p2([1.0, 0.0]),
                p2([-1.0, 0.0]),
                p2([3.0, 0.0]),
                Sense::Forward,
            ),
        ],
        2.0,
    )
}

// ---- sheets written through Draft ------------------------------------------------------------

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// A sheet being written: every face's both sides the outside.
struct Sheet {
    d: Draft,
    outside: ShellId,
    curves: std::collections::BTreeMap<EdgeId, (Curve, Extent1d)>,
    points: std::collections::BTreeMap<VertexId, Point3>,
}

impl Sheet {
    fn new() -> Self {
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        Self {
            d,
            outside,
            curves: std::collections::BTreeMap::new(),
            points: std::collections::BTreeMap::new(),
        }
    }

    fn vertex(&mut self, p: Point3) -> VertexId {
        let v = self.d.add_vertex(VertexRecord::new(p)).unwrap();
        self.points.insert(v, p);
        v
    }

    fn edge(&mut self, curve: Curve, lo: f64, hi: f64, ends: [VertexId; 2]) -> EdgeId {
        let interval = Extent1d::new(lo, hi).unwrap();
        let e = self
            .d
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval,
                },
                ends,
            ))
            .unwrap();
        self.curves.insert(e, (curve, interval));
        e
    }

    fn line(&mut self, a: VertexId, b: VertexId) -> EdgeId {
        let (p, q) = (self.points[&a], self.points[&b]);
        self.edge(Curve::Line(Line::new(p, q - p).unwrap()), 0.0, 1.0, [a, b])
    }

    fn curve_of(&self, e: EdgeId) -> (Curve, Extent1d) {
        self.curves[&e].clone()
    }

    /// A face of `surface` with one loop of `uses`, each with its pcurve; `turn` writes the
    /// loop the other way round.
    fn face_with(
        &mut self,
        surface: Surface,
        uses: Vec<(EdgeId, Sense, Curve2)>,
        turn: bool,
    ) -> FaceId {
        let mut uses: Vec<EdgeUse> = uses
            .into_iter()
            .map(|(e, s, c)| {
                let (_, interval) = self.curve_of(e);
                let s = if turn { s.reversed() } else { s };
                EdgeUse::new(e, s, UseGeom::Pcurve { curve: c, interval })
            })
            .collect();
        if turn {
            uses.reverse();
        }
        self.d
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap()
    }

    /// As [`Sheet::face_with`], each pcurve the closed form `pcurve_of` gives.
    fn face(&mut self, surface: Surface, uses: &[(EdgeId, Sense)], turn: bool) {
        let res = doc().resolution();
        let uses = uses
            .iter()
            .map(|&(e, s)| {
                let (c, i) = self.curve_of(e);
                (e, s, pcurve_of(&c, &surface, i, res).unwrap())
            })
            .collect();
        self.face_with(surface, uses, turn);
    }
}

/// A flat net beside the floor, in its plane: `S(u, v) = (x(u), -2 v, 0)`, `x` piecewise
/// linear with a knot of full multiplicity at `u = 0.3` (`x(0.3) = 1`, `x(1) = 4`), so its
/// partial along the edge jumps there (10/3 to 30/7) though the face is one flat sheet; the
/// pcurves read the net at the edge's own points (pieces cut where they cross the knot line,
/// at `t = 0.25` along the floor's edge). Returns the sheet, the edge with the floor and the
/// net's face. The two faces are tangent along the edge: their normals agree exactly.
pub fn kinked_net_beside_plane() -> (Brep, EdgeId, FaceId) {
    let floor = Surface::Plane(Plane::new(Frame::WORLD));
    let col = |x: f64| [[x, 0.0, 0.0], [x, -2.0, 0.0]];
    let patch = Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(1, vec![0.0, 0.0, 0.3, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, [col(0.0), col(1.0), col(4.0)].concat()).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let line2 = |o: [f64; 2], d: [f64; 2]| {
        Curve2::Line(Line2::new(Point2::new(o[0], o[1]), Vec2::new(d[0], d[1])).unwrap())
    };
    // piecewise linear pcurves, their knot where the edge crosses x = 1
    let broken = |knot: f64, pts: [[f64; 2]; 3]| {
        Curve2::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, knot, 1.0, 1.0]).unwrap(),
                pts.to_vec(),
                None,
            )
            .unwrap(),
        ))
    };
    let body = first_finished(|ta, tb| {
        let mut s = Sheet::new();
        let a = s.vertex(pt([0.0, 0.0, 0.0]));
        let b = s.vertex(pt([4.0, 0.0, 0.0]));
        let fa = s.vertex(pt([4.0, 4.0, 0.0]));
        let fb = s.vertex(pt([0.0, 4.0, 0.0]));
        let pa = s.vertex(pt([4.0, -2.0, 0.0]));
        let pb = s.vertex(pt([0.0, -2.0, 0.0]));
        let e = s.line(a, b);
        let f1 = s.line(b, fa);
        let f2 = s.line(fa, fb);
        let f3 = s.line(fb, a);
        let p1 = s.line(b, pa);
        let p2 = s.line(pa, pb);
        let p3 = s.line(pb, a);
        s.face(
            floor.clone(),
            &[
                (e, Sense::Forward),
                (f1, Sense::Forward),
                (f2, Sense::Forward),
                (f3, Sense::Forward),
            ],
            ta,
        );
        s.face_with(
            patch.clone(),
            vec![
                (
                    e,
                    Sense::Reversed,
                    broken(0.25, [[0.0, 0.0], [0.3, 0.0], [1.0, 0.0]]),
                ),
                (p3, Sense::Reversed, line2([0.0, 1.0], [0.0, -1.0])),
                (
                    p2,
                    Sense::Reversed,
                    broken(0.75, [[1.0, 1.0], [0.3, 1.0], [0.0, 1.0]]),
                ),
                (p1, Sense::Reversed, line2([1.0, 0.0], [0.0, 1.0])),
            ],
            tb,
        );
        s
    });
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id();
    let plane = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let e = between(&body, plane, face)[0];
    (body, e, face)
}

/// The first of the four ways to write two faces' loops that `finish` takes.
fn first_finished(build: impl Fn(bool, bool) -> Sheet) -> Brep {
    let mut why = Vec::new();
    for (a, b) in [(false, false), (true, false), (false, true), (true, true)] {
        match build(a, b).d.finish(&doc()) {
            Ok((body, _)) => return body,
            Err(u) => why.push(format!("{:?}", u.cause)),
        }
    }
    panic!("no way round finishes: {why:?}");
}

/// A scoop: the plane `z = 0` inside the ellipse arc `t in [-0.5, pi + 0.5]` closed by its
/// chord, and the wall of radius `r` rising from that arc, its axis tilted by `tilt` from z
/// towards x, to the height 2. Returns the sheet and the arc. The wall meets the floor at
/// `pi / 2 - tilt` at `t = 0` and `pi / 2 + tilt` at `t = pi`, between them in between.
pub fn tilted_sheet(tilt: f64, r: f64) -> (Brep, EdgeId) {
    let axis = Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt));
    let (t0, t1) = (-0.5, std::f64::consts::PI + 0.5);
    let h = 2.0;
    let ellipse = |o: Point3| {
        Curve::Ellipse(
            Ellipse::new(
                Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
                Length::from_mm(r / fmath::cos(tilt)),
                Length::from_mm(r),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    let bottom = ellipse(Point3::ORIGIN);
    let top = ellipse(Point3::ORIGIN + axis * (h / fmath::cos(tilt)));
    let wall = Surface::Cylinder(
        Cylinder::new(
            // the seam at -y, outside the patch
            Frame::new(Point3::ORIGIN, axis, Vec3::new(0.0, -1.0, 0.0)).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let floor = Surface::Plane(Plane::new(Frame::WORLD));
    let body = first_finished(|ta, tb| {
        let mut s = Sheet::new();
        let v0 = s.vertex(bottom.point(t0));
        let v1 = s.vertex(bottom.point(t1));
        let w0 = s.vertex(top.point(t0));
        let w1 = s.vertex(top.point(t1));
        let arc = s.edge(bottom.clone(), t0, t1, [v0, v1]);
        let chord = s.line(v1, v0);
        let up0 = s.line(v0, w0);
        let up1 = s.line(v1, w1);
        let crest = s.edge(top.clone(), t0, t1, [w0, w1]);
        s.face(
            floor.clone(),
            &[(arc, Sense::Forward), (chord, Sense::Forward)],
            ta,
        );
        s.face(
            wall.clone(),
            &[
                (arc, Sense::Reversed),
                (up0, Sense::Forward),
                (crest, Sense::Forward),
                (up1, Sense::Reversed),
            ],
            tb,
        );
        s
    });
    // the arc is the one edge on an ellipse with two fins
    let rim = body
        .edges()
        .find(|e| {
            e.fins().len() == 2
                && matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Ellipse(_),
                        ..
                    }
                )
        })
        .map(scx_brep::Edge::id);
    (body, rim.unwrap())
}

fn nurbs_line() -> Curve {
    // a straight line along x from 0 to 4 at an uneven speed: quadratic, interior knots
    let pts: Vec<[f64; 3]> = [0.0, 0.5, 2.0, 3.0, 4.0]
        .iter()
        .map(|&x| [x, 0.0, 0.0])
        .collect();
    Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap(),
            pts,
            None,
        )
        .unwrap(),
    ))
}

/// The floor `z = 0` and the wall `y = 0` over `[0, 4]` each, meeting square along x on a
/// NURBS curve with interior knots. Returns the sheet and the crease.
pub fn nurbs_crease() -> (Brep, EdgeId) {
    let floor = Surface::Plane(Plane::new(Frame::WORLD));
    let wall = Surface::Plane(Plane::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let crease = nurbs_line();
    let body = first_finished(|ta, tb| {
        let mut s = Sheet::new();
        let a = s.vertex(pt([0.0, 0.0, 0.0]));
        let b = s.vertex(pt([4.0, 0.0, 0.0]));
        let fa = s.vertex(pt([4.0, 4.0, 0.0]));
        let fb = s.vertex(pt([0.0, 4.0, 0.0]));
        let wa = s.vertex(pt([4.0, 0.0, 4.0]));
        let wb = s.vertex(pt([0.0, 0.0, 4.0]));
        let e = s.edge(crease.clone(), 0.0, 3.0, [a, b]);
        let f1 = s.line(b, fa);
        let f2 = s.line(fa, fb);
        let f3 = s.line(fb, a);
        let w1 = s.line(b, wa);
        let w2 = s.line(wa, wb);
        let w3 = s.line(wb, a);
        s.face(
            floor.clone(),
            &[
                (e, Sense::Forward),
                (f1, Sense::Forward),
                (f2, Sense::Forward),
                (f3, Sense::Forward),
            ],
            ta,
        );
        s.face(
            wall.clone(),
            &[
                (w3, Sense::Reversed),
                (w2, Sense::Reversed),
                (w1, Sense::Reversed),
                (e, Sense::Reversed),
            ],
            tb,
        );
        s
    });
    let e = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        })
        .unwrap()
        .id();
    (body, e)
}

/// The plane `z = 0` over `[0, 4] x [0, 4]` and a flat NURBS patch rising from its edge
/// along x at 45 degrees. Returns the sheet, the shared edge and the NURBS face.
pub fn nurbs_meets_plane() -> (Brep, EdgeId, FaceId) {
    let floor = Surface::Plane(Plane::new(Frame::WORLD));
    // S(u, v) = (4 u, -2 v, 2 v): u along x, v up and out at 45 degrees
    let patch = Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(
                2,
                2,
                vec![
                    [0.0, 0.0, 0.0],
                    [0.0, -2.0, 2.0],
                    [4.0, 0.0, 0.0],
                    [4.0, -2.0, 2.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap(),
    ));
    let line2 = |o: [f64; 2], d: [f64; 2]| {
        Curve2::Line(Line2::new(Point2::new(o[0], o[1]), Vec2::new(d[0], d[1])).unwrap())
    };
    let body = first_finished(|ta, tb| {
        let mut s = Sheet::new();
        let a = s.vertex(pt([0.0, 0.0, 0.0]));
        let b = s.vertex(pt([4.0, 0.0, 0.0]));
        let fa = s.vertex(pt([4.0, 4.0, 0.0]));
        let fb = s.vertex(pt([0.0, 4.0, 0.0]));
        let pa = s.vertex(pt([4.0, -2.0, 2.0]));
        let pb = s.vertex(pt([0.0, -2.0, 2.0]));
        let e = s.line(a, b);
        let f1 = s.line(b, fa);
        let f2 = s.line(fa, fb);
        let f3 = s.line(fb, a);
        let p1 = s.line(b, pa);
        let p2 = s.line(pa, pb);
        let p3 = s.line(pb, a);
        s.face(
            floor.clone(),
            &[
                (e, Sense::Forward),
                (f1, Sense::Forward),
                (f2, Sense::Forward),
                (f3, Sense::Forward),
            ],
            ta,
        );
        // uv pcurves of the patch's boundary, each at its line's parameter in [0, 1]
        s.face_with(
            patch.clone(),
            vec![
                (e, Sense::Reversed, line2([0.0, 0.0], [1.0, 0.0])),
                (p3, Sense::Reversed, line2([0.0, 1.0], [0.0, -1.0])),
                (p2, Sense::Reversed, line2([1.0, 1.0], [-1.0, 0.0])),
                (p1, Sense::Reversed, line2([1.0, 0.0], [0.0, 1.0])),
            ],
            tb,
        );
        s
    });
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id();
    let plane = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let e = between(&body, plane, face)[0];
    (body, e, face)
}

/// The plane `z = 0` over `[0, 4] x [0, 4]` and a NURBS patch leaving its edge along x
/// towards -y: `S(u, v) = (4 u, -b_x(v), b_z(v))`, `b` the Bezier curve of the control
/// points `profile` (in the patch's `(-y, z)` plane, the first at the origin), straight
/// along x. The pin's `line_into`, a line into a transition curve, extruded. Returns the
/// sheet, the shared edge and the NURBS face.
pub fn plane_into_bezier(profile: &[[f64; 2]]) -> (Brep, EdgeId, FaceId) {
    plane_into_bezier_in(profile, 1)
}

/// [`plane_into_bezier`] with the shared edge's pcurve on the patch in `spans` equal linear
/// pieces, one straight line all the same.
pub fn plane_into_bezier_in(profile: &[[f64; 2]], spans: usize) -> (Brep, EdgeId, FaceId) {
    let n = profile.len() - 1;
    let bezier = || KnotVector::new(n, [vec![0.0; n + 1], vec![1.0; n + 1]].concat()).unwrap();
    let at = |x: f64, q: [f64; 2]| [x, -q[0], q[1]];
    let column = |x: f64| profile.iter().map(|&q| at(x, q)).collect::<Vec<_>>();
    let patch = Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            bezier(),
            Net::new(2, n + 1, [column(0.0), column(4.0)].concat()).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let rim = |x: f64, back: bool| {
        let mut pts = column(x);
        if back {
            pts.reverse();
        }
        Curve::Nurbs(Arc::new(NurbsCurve::new(bezier(), pts, None).unwrap()))
    };
    let end = at(0.0, profile[n]);
    let along = (0..=spans).map(|i| i as f64 / spans as f64);
    let knots: Vec<f64> = [0.0]
        .into_iter()
        .chain(along.clone())
        .chain([1.0])
        .collect();
    let shared = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(1, knots).unwrap(),
            along.map(|u| [u, 0.0]).collect(),
            None,
        )
        .unwrap(),
    ));
    let back =
        Curve::Line(Line::new(pt([4.0, end[1], end[2]]), Vec3::new(-4.0, 0.0, 0.0)).unwrap());
    let ends = [rim(0.0, true), rim(4.0, false), back];
    floor_and_patch(&patch, [0.0, 1.0], &shared, &ends)
}

/// The plane `z = 0` over `[0, 4] x [0, 4]` and a patch 2 wide from its edge along x, level but for its middle: `S(u, v) = (4 u, -2 v, 2 v s(u))`, `s` linear
/// between 0 at the ends and at `u = 1/2 -+ 1/512` and `slope` at `u = 1/2`. The two meet smoothly
/// but for a 128th of a millimetre about `x = 2`, where the angle rises to `atan(slope)`.
pub fn plane_beside_a_tilt_in_the_middle(slope: f64) -> (Brep, EdgeId, FaceId) {
    let (lo, hi) = (0.5 - 1.0 / 512.0, 0.5 + 1.0 / 512.0);
    let us = [0.0, lo, 0.5, hi, 1.0];
    let knots = || KnotVector::new(1, vec![0.0, 0.0, lo, 0.5, hi, 1.0, 1.0]).unwrap();
    let up = |u: f64| if u == 0.5 { 2.0 * slope } else { 0.0 };
    let rows = us
        .iter()
        .flat_map(|&u| [[4.0 * u, 0.0, 0.0], [4.0 * u, -2.0, up(u)]])
        .collect();
    let patch = Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            knots(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, rows).unwrap(),
            None,
        )
        .unwrap(),
    ));
    // the far side, run from x = 4 back to 0: symmetric, so its knots are the net's
    let far = us.iter().rev().map(|&u| [4.0 * u, -2.0, up(u)]).collect();
    let far = Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), far, None).unwrap()));
    let side = |x: f64, y: f64, d: f64| {
        Curve::Line(Line::new(pt([x, y, 0.0]), Vec3::new(0.0, d, 0.0)).unwrap())
    };
    let shared = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let ends = [side(0.0, -2.0, 2.0), side(4.0, 0.0, -2.0), far];
    floor_and_patch(&patch, [0.0, 1.0], &shared, &ends)
}

/// The plane `z = 0` and a patch 2 wide from its edge along x over `u` in `over`, flat but for a
/// bump: `S(u, v) = (4 u, -2 v, 0.04 v^k 64 s^3 (1 - s)^3)`, `s` running from 0 to 1 over `bump`
/// and the height 0 outside it. Along the edge the height's derivatives across it below the `k`th
/// are 0, and the `k`th is `0.04 k! / 2^k` at the bump's middle, its largest, where `s = 1/2`.
pub fn plane_beside_a_bump(k: usize, bump: [f64; 2], over: [f64; 2]) -> (Brep, EdgeId) {
    let mut cuts = vec![0.0, bump[0], bump[1], 1.0];
    cuts.dedup();
    let mut knots = vec![0.0; 7];
    let mut rows = vec![];
    for w in cuts.windows(2) {
        for i in usize::from(!rows.is_empty())..=6 {
            let x = 4.0 * (w[0] + (w[1] - w[0]) * i as f64 / 6.0);
            let up = |j| {
                if w[0] == bump[0] && i == 3 && j == k {
                    0.04 * 3.2
                } else {
                    0.0
                }
            };
            rows.extend((0..=k).map(|j| [x, -2.0 * j as f64 / k as f64, up(j)]));
        }
        knots.extend([w[1]; 6]);
    }
    knots.push(1.0);
    let net = NurbsSurface::<3>::new(
        KnotVector::new(6, knots).unwrap(),
        KnotVector::new(k, [vec![0.0; k + 1], vec![1.0; k + 1]].concat()).unwrap(),
        Net::new(rows.len() / (k + 1), k + 1, rows).unwrap(),
        None,
    )
    .unwrap();
    let [lo, hi] = over;
    let side = |u| net.iso(ParamAxis::U, u).unwrap();
    let back = net.iso(ParamAxis::V, 1.0).unwrap();
    let back = back.trimmed(Extent1d::new(lo, hi).unwrap()).unwrap();
    let rims = [side(lo).reversed(), side(hi), back.reversed()];
    let rims = rims.map(|c| Curve::Nurbs(Arc::new(c)));
    let shared = Line2::new(Point2::new(lo, 0.0), Vec2::new(hi - lo, 0.0)).unwrap();
    let patch = Surface::Nurbs(Arc::new(net));
    let (body, e, _) = floor_and_patch(&patch, over, &Curve2::Line(shared), &rims);
    (body, e)
}

/// The plane `z = 0`, 4 deep, and `patch` over `u` in `over`, `v` in `[0, 1]`, `x = 4 u`, whose
/// side `v = 0` is the floor's edge along x, `shared` that edge's pcurve on it. `rims` are its other sides, a NURBS curve over its domain and
/// any other over `[0, 1]`: the least `u` run back to the floor, the greatest run out from it,
/// `v = 1` run back in x. Returns the sheet, the shared edge and the patch's face.
fn floor_and_patch(
    patch: &Surface,
    over: [f64; 2],
    shared: &Curve2,
    rims: &[Curve; 3],
) -> (Brep, EdgeId, FaceId) {
    let floor = Surface::Plane(Plane::new(Frame::WORLD));
    let line2 = |o: [f64; 2], d: [f64; 2]| {
        Curve2::Line(Line2::new(Point2::new(o[0], o[1]), Vec2::new(d[0], d[1])).unwrap())
    };
    let [x0, x1] = over.map(|u| 4.0 * u);
    let spans = rims.each_ref().map(|c| match c {
        Curve::Nurbs(n) => [n.domain().min(), n.domain().max()],
        _ => [0.0, 1.0],
    });
    let [[_, near_end], _, [back_start, _]] = spans;
    let body = first_finished(|ta, tb| {
        let mut s = Sheet::new();
        let a = s.vertex(pt([x0, 0.0, 0.0]));
        let b = s.vertex(pt([x1, 0.0, 0.0]));
        let fa = s.vertex(pt([x1, 4.0, 0.0]));
        let fb = s.vertex(pt([x0, 4.0, 0.0]));
        let pa = s.vertex(rims[1].point(spans[1][1]));
        let pb = s.vertex(rims[0].point(spans[0][0]));
        let [near, out, back] = rims.clone();
        let e = s.line(a, b);
        let f1 = s.line(b, fa);
        let f2 = s.line(fa, fb);
        let f3 = s.line(fb, a);
        let p1 = s.edge(out, spans[1][0], spans[1][1], [b, pa]);
        let p2 = s.edge(back, spans[2][0], spans[2][1], [pa, pb]);
        let p3 = s.edge(near, spans[0][0], spans[0][1], [pb, a]);
        s.face(
            floor.clone(),
            &[
                (e, Sense::Forward),
                (f1, Sense::Forward),
                (f2, Sense::Forward),
                (f3, Sense::Forward),
            ],
            ta,
        );
        s.face_with(
            patch.clone(),
            vec![
                (e, Sense::Reversed, shared.clone()),
                (p3, Sense::Reversed, line2([over[0], near_end], [0.0, -1.0])),
                (
                    p2,
                    Sense::Reversed,
                    line2([over[1] + back_start, 1.0], [-1.0, 0.0]),
                ),
                (p1, Sense::Reversed, line2([over[1], 0.0], [0.0, 1.0])),
            ],
            tb,
        );
        s
    });
    let face = |net: bool| {
        let is = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_)) == net;
        body.faces().find(is).unwrap().id()
    };
    let e = between(&body, face(false), face(true))[0];
    let face = face(true);
    (body, e, face)
}

/// Two flat sheets a quarter of a millimetre apart, `y = 0` and `y = -1/4`. The first lies on a net
/// that turns back on itself past the face's end: along `u` it runs from `x = 0` to 9 on `y = 0`
/// (the face stops at `u = 1/2`, `x = 8`), then down and back to `x = 1` on `y = -1/4`, on no
/// face. Its long edges' pcurves run unevenly (`u = 1/8` at a 64th of the edge), so that a step of
/// Newton's from `u = 0` toward a point of the edge lands on the far strand. The second sheet is
/// the rectangle `x` from 1/2 to 3/2, `z` from -1/2 to 1/2.
pub fn net_that_turns_back_beside_a_flat() -> (Brep, Brep) {
    let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = |ku: Vec<f64>, rows: Vec<[f64; 3]>| {
        let ku = KnotVector::new(1, ku).unwrap();
        let net = Net::new(rows.len() / 2, 2, rows).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::<3>::new(ku, ends(), net, None).unwrap(),
        ))
    };
    let along = |u: &[f64], pts: Vec<[f64; 2]>| {
        let mut knots = vec![0.0];
        knots.extend_from_slice(u);
        knots.push(1.0);
        let k = KnotVector::new(1, knots).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    };
    // one face, its corners and its edges' pcurves in turn
    let sheet = |surface: Surface, corners: [[f64; 3]; 4], pcurves: [Curve2; 4]| {
        let mut s = Sheet::new();
        let v = corners.map(|p| s.vertex(pt(p)));
        let edges = [0, 1, 2, 3].map(|i| s.line(v[i], v[(i + 1) % 4]));
        let uses = edges.into_iter().zip(pcurves);
        let uses = uses.map(|(e, c)| (e, Sense::Forward, c)).collect();
        s.face_with(surface, uses, false);
        s.d.finish(&doc()).unwrap().0
    };
    let rows = [
        [0.0, 0.0],
        [0.125, 0.0],
        [8.0, 0.0],
        [9.0, 0.0],
        [9.0, -0.25],
        [1.0, -0.25],
    ];
    let rows = rows.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
    let turned = sheet(
        net(
            vec![0.0, 0.0, 0.125, 0.5, 0.625, 0.75, 1.0, 1.0],
            rows.collect(),
        ),
        [
            [0.0, 0.0, 0.0],
            [8.0, 0.0, 0.0],
            [8.0, 0.0, 1.0],
            [0.0, 0.0, 1.0],
        ],
        [
            along(
                &[0.0, 1.0 / 64.0, 1.0],
                vec![[0.0, 0.0], [0.125, 0.0], [0.5, 0.0]],
            ),
            along(&[0.0, 1.0], vec![[0.5, 0.0], [0.5, 1.0]]),
            along(
                &[0.0, 63.0 / 64.0, 1.0],
                vec![[0.5, 1.0], [0.125, 1.0], [0.0, 1.0]],
            ),
            along(&[0.0, 1.0], vec![[0.0, 1.0], [0.0, 0.0]]),
        ],
    );
    let corner = |u: f64, v: f64| [0.5 + u, -0.25, v - 0.5];
    let flat = sheet(
        net(
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                corner(0.0, 0.0),
                corner(0.0, 1.0),
                corner(1.0, 0.0),
                corner(1.0, 1.0),
            ],
        ),
        [
            corner(0.0, 0.0),
            corner(1.0, 0.0),
            corner(1.0, 1.0),
            corner(0.0, 1.0),
        ],
        [
            along(&[0.0, 1.0], vec![[0.0, 0.0], [1.0, 0.0]]),
            along(&[0.0, 1.0], vec![[1.0, 0.0], [1.0, 1.0]]),
            along(&[0.0, 1.0], vec![[1.0, 1.0], [0.0, 1.0]]),
            along(&[0.0, 1.0], vec![[0.0, 1.0], [0.0, 0.0]]),
        ],
    );
    (turned, flat)
}

/// A flat sheet from the line along x at the origin, 2 wide.
#[derive(Clone, Copy)]
pub struct Leaf {
    /// The direction square to x it leaves the line in.
    pub way: [f64; 2],
    /// Whether it is written as a net, else a plane.
    pub net: bool,
    /// Whether it runs along all of the line, `x` from 0 to 4, else to 2 only.
    pub whole: bool,
}

/// `leaves` on one line, written in the order given: they all share its edge `x` from 0 to 2,
/// and the whole ones the edge from 2 to 4 too. Returns the sheet, the two edges and the leaves'
/// faces.
pub fn leaves_on_a_line(leaves: &[Leaf]) -> (Brep, [EdgeId; 2], Vec<FaceId>) {
    let mut s = Sheet::new();
    let [a, m, b] = [0.0, 2.0, 4.0].map(|x| s.vertex(pt([x, 0.0, 0.0])));
    let line = [s.line(a, m), s.line(m, b)];
    let mut faces = Vec::new();
    for leaf in leaves {
        let [y, z] = leaf.way;
        let long = if leaf.whole { 4.0 } else { 2.0 };
        let far = |x: f64| [x, 2.0 * y, 2.0 * z];
        let (surface, size) = if leaf.net {
            let one = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let rows = vec![[0.0; 3], far(0.0), [long, 0.0, 0.0], far(long)];
            let net = Net::new(2, 2, rows).unwrap();
            let net = NurbsSurface::<3>::new(one(), one(), net, None).unwrap();
            (Surface::Nurbs(Arc::new(net)), [long, 2.0])
        } else {
            let up = Vec3::X.cross(Vec3::new(0.0, y, z));
            let frame = Frame::new(Point3::ORIGIN, up, Vec3::X).unwrap();
            (Surface::Plane(Plane::new(frame)), [1.0, 1.0])
        };
        // the image of the straight way between two places, `x` and how far out
        let image = |p: [f64; 2], q: [f64; 2]| {
            let [p, q] = [p, q].map(|p| Point2::new(p[0] / size[0], p[1] / size[1]));
            Curve2::Line(Line2::new(p, q - p).unwrap())
        };
        let mut uses = vec![(line[0], Sense::Forward, image([0.0, 0.0], [2.0, 0.0]))];
        if leaf.whole {
            uses.push((line[1], Sense::Forward, image([2.0, 0.0], [4.0, 0.0])));
        }
        let last = if leaf.whole { b } else { m };
        let [p, q] = [long, 0.0].map(|x| s.vertex(pt(far(x))));
        for (ends, from, to) in [
            ([last, p], [long, 0.0], [long, 2.0]),
            ([p, q], [long, 2.0], [0.0, 2.0]),
            ([q, a], [0.0, 2.0], [0.0, 0.0]),
        ] {
            uses.push((s.line(ends[0], ends[1]), Sense::Forward, image(from, to)));
        }
        faces.push(s.face_with(surface, uses, false));
    }
    let zone = doc().resolution().zone().mm();
    for e in line {
        s.d.order_fins(e, zone).unwrap();
    }
    let (body, _) = s.d.finish(&doc()).unwrap();
    (body, line, faces)
}
