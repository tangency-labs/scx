// Written for solidcorex. Apache-2.0.
//! Faces that share an edge their intersection runs on past (PF805). A plane and a cylinder
//! (radius 2 about the y axis, `theta` from its top) share the arc `theta` 0 to 0.5 at `y = 0`,
//! both as NURBS images, so the general intersector traces their circle again. At `theta = 0`
//! the arc is tangent to the top side of the plane's box: the rim strip there stops the
//! branch about 1e-4 short of the arc's end, as it does on a round over a notch.
//!
//! **Truth.** Past the arc both faces close in and then open again over `theta` from `o0` to
//! `o1`, where the circle runs through the inside of both: they cross there, as deep as the
//! middle of the span lies from the plane face's radial sides, `2 sin((o1 - o0) / 2)`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, Scope, check, faces_cross};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Plane, Surface};

const R: f64 = 2.0;
const ARC: f64 = 0.5;

fn at(r: f64, theta: f64, y: f64) -> Point3 {
    Point3::new(r * fmath::sin(theta), y, r * fmath::cos(theta))
}

/// The frame of the circle of the cylinder at `y`: `theta` about it from its top.
fn round(y: f64) -> Frame {
    Frame::new(Point3::new(0.0, y, 0.0), Vec3::Y, Vec3::Z).unwrap()
}

struct Sheet {
    d: Draft,
}

impl Sheet {
    fn v(&mut self, p: Point3) -> VertexId {
        self.d.add_vertex(VertexRecord::new(p)).unwrap()
    }

    fn point(&self, v: VertexId) -> Point3 {
        self.d.vertex(v).unwrap().point()
    }

    fn line(&mut self, a: VertexId, b: VertexId) -> (EdgeId, Sense) {
        let (p, q) = (self.point(a), self.point(b));
        self.edge(Curve::Line(Line::new(p, q - p).unwrap()), 0.0, 1.0, [a, b])
    }

    /// The arc at `y` from `t0` to `t1` (either way round).
    fn arc(&mut self, y: f64, t0: f64, t1: f64, a: VertexId, b: VertexId) -> (EdgeId, Sense) {
        let c = Curve::Circle(Circle::new(round(y), Length::from_mm(R), Sense::Forward).unwrap());
        if t0 < t1 {
            self.edge(c, t0, t1, [a, b])
        } else {
            (self.edge(c, t1, t0, [b, a]).0, Sense::Reversed)
        }
    }

    fn edge(&mut self, curve: Curve, lo: f64, hi: f64, ends: [VertexId; 2]) -> (EdgeId, Sense) {
        let interval = Extent1d::new(lo, hi).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        (
            self.d.add_edge(EdgeGeom::new(shape, ends)).unwrap(),
            Sense::Forward,
        )
    }
}

/// The two faces, crossing over `open` (the plane's reaching from radius 1 to `out` there), or
/// each closed past the shared arc.
fn sheet(open: Option<([f64; 2], f64)>) -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let (p0, p1) = (s.v(at(R, 0.0, 0.0)), s.v(at(R, ARC, 0.0)));
    let shared = s.arc(0.0, 0.0, ARC, p0, p1);

    // The plane's face, under the arc: normal -y, uv = (x, z).
    let centre = s.v(Point3::new(0.0, 0.0, 0.0));
    let mut ring = vec![p0, centre];
    if let Some(([o0, o1], out)) = open {
        ring.extend([(out, o1), (out, o0), (1.0, o0), (1.0, ARC)].map(|(r, t)| s.v(at(r, t, 0.0))));
    }
    ring.push(p1);
    let mut flat: Vec<_> = ring.windows(2).map(|w| s.line(w[0], w[1])).collect();
    flat.push((shared.0, Sense::Reversed));
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap(),
    ));

    // The cylinder's face, on the side y > 0 of the arc: uv = (theta, y).
    let mut corners = vec![(ARC, 0.0)];
    if let Some(([o0, o1], _)) = open {
        corners.extend([(ARC, 1.0), (o0, 1.0), (o0, -1.0), (o1, -1.0), (o1, 2.0)]);
    } else {
        corners.push((ARC, 2.0));
    }
    corners.extend([(0.0, 2.0), (0.0, 0.0)]);
    let mut wall = vec![shared];
    let mut from = p1;
    for w in corners.windows(2) {
        let ((t0, y0), (t1, y1)) = (w[0], w[1]);
        let to = if (t1, y1) == (0.0, 0.0) {
            p0
        } else {
            s.v(at(R, t1, y1))
        };
        wall.push(if t0 == t1 {
            s.line(from, to)
        } else {
            s.arc(y0, t0, t1, from, to)
        });
        from = to;
    }
    let cylinder =
        Surface::Cylinder(Cylinder::new(round(0.0), Length::from_mm(R), Sense::Forward).unwrap());

    for (surface, uses) in [(plane, flat), (cylinder, wall)] {
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    twin(&s.d.finish(&doc).map_err(|u| u.cause).unwrap().0, |_| true)
}

/// `body` with every face whose surface `pick` takes rewritten as the NURBS image of its
/// surface over its uv box.
fn twin(body: &Brep, pick: impl Fn(&Surface) -> bool) -> Brep {
    let images: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| pick(f.surface()))
        .map(|f| {
            let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut d = body.clone().into_draft();
    for (id, s) in images {
        d.face_mut(id).unwrap().surface = s;
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn found(b: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    faces_cross(b, &mut cx).unwrap()
}

/// Nothing but the crossing is wrong with the sheet: its edges lie on its faces and end at its
/// vertices.
fn sound(b: &Brep) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = check(b, &mut cx, Scope::Full).unwrap();
    assert!(
        f.undecided.is_empty()
            && f.list
                .iter()
                .all(|x| matches!(x, Finding::FacesCross { .. })),
        "{:?} {:?}",
        f.list,
        f.undecided
    );
}

/// The one crossing holds the truth's depth, its witness on the circle within the opening.
fn crosses(open: [f64; 2], out: f64) {
    crossing_of(&sheet(Some((open, out))), open);
}

/// `b`, a sheet open over `open`, is sound but for the one crossing there.
fn crossing_of(b: &Brep, open: [f64; 2]) {
    sound(b);
    let f = found(b);
    let [
        Finding::FacesCross {
            witness,
            depth,
            allowed,
            ..
        },
    ] = &f.list[..]
    else {
        panic!("{open:?}: {:?} {:?}", f.list, f.undecided);
    };
    let truth = 2.0 * fmath::sin((open[1] - open[0]) / 2.0);
    assert!(
        depth.lower() > allowed.mm()
            && depth.lower() <= truth * (1.0 + 1e-6)
            && depth.upper() >= truth * (1.0 - 1e-6),
        "{open:?}: {depth:?} for {truth}"
    );
    let theta = fmath::atan2(witness.x, witness.z);
    assert!(
        open[0] < theta && theta < open[1] && theta < PI,
        "{witness:?}"
    );
    assert!(witness.y.abs() < 1e-5 && (fmath::hypot(witness.x, witness.z) - R).abs() < 1e-5);
}

#[test]
fn a_branch_that_runs_on_from_a_shared_edge_into_both_faces_is_found() {
    crosses([1.0, 1.4], 3.0);
    crosses([0.7, 1.4], 2.6);
}

/// The opening begins 2e-3 past the arc's end and is 4e-3 long: far less than the spacing of
/// the samples on the arc.
#[test]
fn a_short_crossing_just_past_a_shared_edges_end_is_found() {
    crosses([ARC + 1e-3, ARC + 3e-3], 2.2);
}

/// The branch stops short of the arc's end at the tangent top and is the arc all the same.
#[test]
fn a_shared_edge_tangent_to_a_boxs_side_is_not_searched() {
    let b = sheet(None);
    sound(&b);
    let f = found(&b);
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
}

/// Two faces that touch along a line in the middle of both, the plane dipping `dip` into the
/// cylinder's top: `y` from -1 to 1 on the plane and to 1.5 on the cylinder.
fn touching(dip: f64) -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let z = R - dip;
    let corners = [(-0.7, -1.0), (0.8, -1.0), (0.8, 1.0), (-0.7, 1.0)];
    let vs = corners.map(|(x, y)| s.v(Point3::new(x, y, z)));
    let flat = (0..4).map(|i| s.line(vs[i], vs[(i + 1) % 4])).collect();
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
    ));
    let (t0, t1) = (-0.5, 0.6);
    let corners = [(t0, -1.5), (t1, -1.5), (t1, 1.5), (t0, 1.5)];
    let vs = corners.map(|(t, y)| s.v(at(R, t, y)));
    let wall = vec![
        s.arc(-1.5, t0, t1, vs[0], vs[1]),
        s.line(vs[1], vs[2]),
        s.arc(1.5, t1, t0, vs[2], vs[3]),
        s.line(vs[3], vs[0]),
    ];
    let cylinder =
        Surface::Cylinder(Cylinder::new(round(0.0), Length::from_mm(R), Sense::Forward).unwrap());
    for (surface, uses) in [(plane, flat), (cylinder, wall)] {
        let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let uses: Vec<(EdgeId, Sense)> = uses;
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    let flat = |s: &Surface| matches!(s, Surface::Plane(_));
    twin(&s.d.finish(&doc).map_err(|u| u.cause).unwrap().0, flat)
}

/// Faces that touch along a line are no crossing, though the line runs through the middle of
/// both (row PF816): its bound is of the two surfaces and says nothing of where they cross.
/// Dipped a hundred tolerances they cross, as deep as the plane's face reaches.
#[test]
fn faces_that_touch_within_the_tolerance_do_not_cross() {
    for dip in [0.0, 0.9e-6] {
        let f = found(&touching(dip));
        assert!(f.is_clean(), "{dip}: {:?} {:?}", f.list, f.undecided);
    }
    let f = found(&touching(1e-4));
    assert!(
        matches!(f.list[..], [Finding::FacesCross { .. }]),
        "{:?} {:?}",
        f.list,
        f.undecided
    );
}

/// Flat sheets that share nothing, each its four corners in order about its normal.
fn flats(sheets: &[[Point3; 4]]) -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    for &[a, b, c, e] in sheets {
        let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let v = [a, b, c, e].map(|p| s.v(p));
        let uses = (0..4).map(|i| s.line(v[i], v[(i + 1) % 4])).collect();
        let plane = Frame::new(a, (b - a).cross(e - a), b - a).unwrap();
        let plane = Surface::Plane(Plane::new(plane));
        let loops = s.d.exact_loops(&plane, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(plane, [shell, shell], loops))
            .unwrap();
    }
    s.d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The rectangle `x` by `y` at `z = 0`.
fn flat(x: [f64; 2], y: [f64; 2]) -> [Point3; 4] {
    [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(i, j)| Point3::new(x[i], y[j], 0.0))
}

/// An upright sheet over the middle of a flat one, its lower free edge `below` it; and two flat
/// sheets in one plane, the second's free edge `below` inside the first.
fn poked(below: f64) -> [Brep; 2] {
    let wall = [(-2.0, -below), (2.0, -below), (2.0, 3.0), (-2.0, 3.0)];
    [
        flats(&[
            flat([-5.0, 5.0], [-5.0, 5.0]),
            wall.map(|(y, z)| Point3::new(0.0, y, z)),
        ]),
        flats(&[
            flat([-5.0, 0.0], [-5.0, 5.0]),
            flat([-below, 5.0], [-2.0, 2.0]),
        ]),
    ]
}

/// Neither sheet reaches further than `below` into the other past its free edge.
#[test]
fn sheets_meeting_within_the_allowance_of_a_free_edge_do_not_cross() {
    for b in poked(5e-6) {
        let f = found(&b);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    }
    for b in poked(1e-3) {
        let f = found(&b);
        let [Finding::FacesCross { depth, .. }] = &f.list[..] else {
            panic!("{f:?}");
        };
        assert!(
            depth.lower() > 0.5e-3 && depth.lower() <= 1e-3 * (1.0 + 1e-6),
            "{depth:?}"
        );
    }
}

/// Row PF7015: a wall that stands through the far corner of a skewed planar patch, both NURBS,
/// reaching past the patch's sides, crosses it: the full check never takes the pair for a touch
/// and leaves neither order of the two clean.
#[test]
fn a_wall_through_a_skewed_patch_s_corner_is_never_cleared() {
    for (long, lean, reach) in [(1.0, 0.5, 1e-2), (1000.0, 1e-3, 1e-2), (1000.0, 1e-5, 1e-2)] {
        let at = |u: f64, v: f64| Point3::new(long * (u + v), lean * long * v, 0.0);
        let patch = [at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)];
        let wide = lean * long;
        let wall = [
            (-reach, -1.0),
            (wide + reach, -1.0),
            (wide + reach, 1.0),
            (-reach, 1.0),
        ]
        .map(|(y, z)| Point3::new(long, y, z));
        for sheets in [[patch, wall], [wall, patch]] {
            let doc = Document::default();
            let mut s = Sheet { d: Draft::new() };
            for [a, b, c, e] in sheets {
                let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
                let v = [a, b, c, e].map(|p| s.v(p));
                let uses = (0..4).map(|i| s.line(v[i], v[(i + 1) % 4])).collect();
                let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let net = [a, e, b, c].map(Point3::to_array).to_vec();
                let net = Net::new(2, 2, net).unwrap();
                let net = NurbsSurface::new(k(), k(), net, None).unwrap();
                let net = Surface::Nurbs(Arc::new(net));
                let loops = s.d.exact_loops(&net, &[uses], &doc).unwrap();
                s.d.add_face(FaceRecord::new(net, [shell, shell], loops))
                    .unwrap();
            }
            let b = s.d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let f = found(&b);
            assert!(
                matches!(&f.list[..], [Finding::FacesCross { .. }]) || !f.undecided.is_empty(),
                "{long} {lean:e}: {f:?}"
            );
            if lean > 1e-4 {
                assert_eq!(f.list.len(), 1, "{long} {lean:e}: {f:?}");
            }
        }
    }
}

/// Two walls that share the straight edge `x = z = 0`, `y` from 0 to 8, and leave it smoothly. The
/// flat one lies in `z = 0`, `x <= 0`, between lines from the edge's ends out to `x = -3`, `y = -1`
/// and `y = 9`. The other leaves along `x`, turns back over the edge and comes down through the
/// flat one: its section is the cubic with `z = t² (3 - 6t)`, which meets `z = 0` again only at
/// `t = 1/2`, where `x = -back`, and steeply. The faces cross along that line, `back` from their
/// shared edge, and the line ends on the second face's own edges, inside the first face.
fn turned_back(back: f64) -> Brep {
    turned_back_at(back, 0.0)
}

/// [`turned_back`] with the second wall leaving the edge `lift` up as it goes out along `x`:
/// its section's second control point raised by `lift` and its third lowered as much, so it
/// still meets `z = 0` at `t = 1/2`, `x = -back`. At `lift = 1` it leaves at 45 degrees, a
/// crease of 135 degrees with the flat one.
fn turned_back_at(back: f64, lift: f64) -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let knots = |d: usize| {
        let k = [vec![0.0; d + 1], vec![1.0; d + 1]].concat();
        KnotVector::new(d, k).unwrap()
    };
    let curve = |s: &mut Sheet, points: Vec<[f64; 3]>, ends: [VertexId; 2]| {
        let c = NurbsCurve::new(knots(points.len() - 1), points, None).unwrap();
        s.edge(Curve::Nurbs(c.into()), 0.0, 1.0, ends)
    };
    let face = |s: &mut Sheet, net: Vec<[f64; 3]>, uses: Vec<(EdgeId, Sense)>| {
        let net = Net::new(4, 2, net).unwrap();
        let wall = NurbsSurface::new(knots(3), knots(1), net, None).unwrap();
        let surface = Surface::Nurbs(Arc::new(wall));
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    };
    let rim_at = [0.0, 8.0].map(|y| [0.0, y, 0.0]);
    let rim = rim_at.map(|q| s.v(Point3::new(q[0], q[1], q[2])));
    let shared = curve(&mut s, rim_at.to_vec(), rim);

    // The flat face: the ruled patch between the lines from (-3, -1) to (0, 0) and from (-3, 9)
    // to (0, 8), uv = (along them, across), round its whole square.
    let lerp = |p: [f64; 3], q: [f64; 3], t: f64| [0, 1, 2].map(|k| p[k] + (q[k] - p[k]) * t);
    let corners = [[-3.0, -1.0, 0.0], [-3.0, 9.0, 0.0]];
    let c = corners.map(|q| s.v(Point3::new(q[0], q[1], q[2])));
    let line = |i: usize| -> Vec<[f64; 3]> {
        (0..4)
            .map(|k| lerp(corners[i], rim_at[i], f64::from(k) / 3.0))
            .collect()
    };
    let low = curve(&mut s, line(0), [c[0], rim[0]]);
    let high = curve(&mut s, line(1), [c[1], rim[1]]);
    let uses = vec![
        low,
        shared,
        (high.0, Sense::Reversed),
        (curve(&mut s, corners.to_vec(), c).0, Sense::Reversed),
    ];
    let net = (0..4)
        .flat_map(|k| [0, 1].map(|i| lerp(corners[i], rim_at[i], f64::from(k) / 3.0)))
        .collect();
    face(&mut s, net, uses);

    // The turned one, uv = (t, y / 8).
    let section = [
        [0.0, 0.0],
        [1.0, lift],
        [(-8.0 * back - 2.0) / 3.0, 1.0 - lift],
        [-1.0, -3.0],
    ];
    let row = |y: f64| section.iter().map(|&[x, z]| [x, y, z]).collect::<Vec<_>>();
    let far = [0.0, 8.0].map(|y| s.v(Point3::new(-1.0, y, -3.0)));
    let across = [0, 1].map(|i| curve(&mut s, row(8.0 * i as f64), [rim[i], far[i]]));
    let side = curve(&mut s, vec![[-1.0, 0.0, -3.0], [-1.0, 8.0, -3.0]], far);
    let uses = vec![
        across[0],
        side,
        (across[1].0, Sense::Reversed),
        (shared.0, Sense::Reversed),
    ];
    let net = section
        .iter()
        .flat_map(|&[x, z]| [0.0, 8.0].map(|y| [x, y, z]))
        .collect();
    face(&mut s, net, uses);
    s.d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// [`turned_back`] with the flat face a plane rectangle, `x` from -3 to 0 and `y` from -1 to 8, so its
/// side at `x = 0` runs a millimetre past the shared edge's start: from (0, -1) to (0, 0) it is
/// a free edge of its own.
fn turned_back_short(back: f64) -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let knots = |d: usize| {
        let k = [vec![0.0; d + 1], vec![1.0; d + 1]].concat();
        KnotVector::new(d, k).unwrap()
    };
    let curve = |s: &mut Sheet, points: Vec<[f64; 3]>, ends: [VertexId; 2]| {
        let c = NurbsCurve::new(knots(points.len() - 1), points, None).unwrap();
        s.edge(Curve::Nurbs(c.into()), 0.0, 1.0, ends)
    };
    let face = |s: &mut Sheet, net: Vec<[f64; 3]>, uses: Vec<(EdgeId, Sense)>| {
        let net = Net::new(4, 2, net).unwrap();
        let wall = NurbsSurface::new(knots(3), knots(1), net, None).unwrap();
        let surface = Surface::Nurbs(Arc::new(wall));
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    };
    let rim_at = [0.0, 8.0].map(|y| [0.0, y, 0.0]);
    let rim = rim_at.map(|q| s.v(Point3::new(q[0], q[1], q[2])));
    let shared = curve(&mut s, rim_at.to_vec(), rim);

    // The flat face, on the plane z = 0.
    let pts = [[-3.0, -1.0, 0.0], [0.0, -1.0, 0.0], [-3.0, 8.0, 0.0]];
    let [c0, c1, c2] = pts.map(|q| s.v(Point3::new(q[0], q[1], q[2])));
    let uses = vec![
        curve(&mut s, vec![pts[0], pts[1]], [c0, c1]),
        curve(&mut s, vec![pts[1], rim_at[0]], [c1, rim[0]]),
        shared,
        curve(&mut s, vec![rim_at[1], pts[2]], [rim[1], c2]),
        curve(&mut s, vec![pts[2], pts[0]], [c2, c0]),
    ];
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
    ));
    let loops = s.d.exact_loops(&plane, &[uses], &doc).unwrap();
    s.d.add_face(FaceRecord::new(plane, [shell, shell], loops))
        .unwrap();

    // The turned one, as in `turned_back_at` with no lift, uv = (t, y / 8).
    let section = [
        [0.0, 0.0],
        [1.0, 0.0],
        [(-8.0 * back - 2.0) / 3.0, 1.0],
        [-1.0, -3.0],
    ];
    let row = |y: f64| section.iter().map(|&[x, z]| [x, y, z]).collect::<Vec<_>>();
    let far = [0.0, 8.0].map(|y| s.v(Point3::new(-1.0, y, -3.0)));
    let across = [0, 1].map(|i| curve(&mut s, row(8.0 * i as f64), [rim[i], far[i]]));
    let side = curve(&mut s, vec![[-1.0, 0.0, -3.0], [-1.0, 8.0, -3.0]], far);
    let uses = vec![
        across[0],
        side,
        (across[1].0, Sense::Reversed),
        (shared.0, Sense::Reversed),
    ];
    let net = section
        .iter()
        .flat_map(|&[x, z]| [0.0, 8.0].map(|y| [x, y, z]))
        .collect();
    face(&mut s, net, uses);
    s.d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// What the full face-crossing search of `b` finds within `budget` units.
fn found_within(b: &Brep, budget: u64) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (
        Settings::new().with_budget(budget),
        Scratch::default(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    faces_cross(b, &mut cx).unwrap()
}

/// Walls that leave their shared edge smoothly and then cross, ten times the zone (1e-5) from
/// it and more, are found to cross: they are not taken as apart for parting beside the edge (row
/// PF965); nearer than that, `walls_that_cross_within_a_few_zones_of_their_shared_edge_are_found`
/// (row PF1813). Walls that turn back without reaching the flat one are clean.
#[test]
fn walls_that_cross_just_past_the_zone_of_their_shared_edge_are_found() {
    let allowed = 1e-5;
    for back in [10.0 * allowed, 1e-3, 0.1] {
        let f = found_within(&turned_back(back), 2_000_000);
        let [Finding::FacesCross { witness, depth, .. }] = &f.list[..] else {
            panic!("{back}: {:?} {:?}", f.list, f.undecided);
        };
        assert!(depth.lower() > allowed, "{back}: {depth:?}");
        assert!((witness.x + back).abs() < 1e-6 && witness.z.abs() < 1e-6);
    }
    let f = found_within(&turned_back(-10.0 * allowed), 2_000_000);
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
}

/// Walls that cross 1.5e-5 and 3e-5 from their shared straight edge (1.5 and 3 zones) are found
/// to cross, as at 1e-4 and more (`walls_that_cross_just_past_the_zone_of_their_shared_edge_are_
/// found`), with the depth past the zone and the witness on the line: the row's truth is the
/// crossing the wall's own turn makes, `back` from the edge, which the pin's surface
/// intersection also finds (row PF1813). They were left undecided (`Exhausted` past 2e6 units)
/// until the edge solve could exclude along the other surface's normal, the march could start on
/// a piece's side it runs along, and a branch was cut as following the shared edge only where
/// it lies on the faces' sheet beside it; now each is found within 2e5 units.
#[test]
fn walls_that_cross_within_a_few_zones_of_their_shared_edge_are_found() {
    let allowed = 1e-5;
    for back in [1.5 * allowed, 3.0 * allowed] {
        let f = found_within(&turned_back(back), 200_000);
        let [Finding::FacesCross { witness, depth, .. }] = &f.list[..] else {
            panic!("{back}: {:?} {:?}", f.list, f.undecided);
        };
        assert!(depth.lower() > allowed, "{back}: {depth:?}");
        assert!((witness.x + back).abs() < 1e-6 && witness.z.abs() < 1e-6);
    }
}

/// Walls at a crease that cross beside it are still found (row PF945): the bands along the
/// edge are proved to hold only the edge's own touch, and the rest of each face is asked, so a
/// crossing a millimetre, a tenth or a ten-thousandth of one from the edge, halfway up the
/// turned wall, is found within a small budget; turned ten allowances past the flat face's
/// edge it is clean within it too. (The ten-thousandth, ten allowances, ran the turned wall's
/// side along the flat face and spent past this budget until row PF1813 decided that side's
/// seed solve along the flat face's normal.)
#[test]
fn walls_that_cross_beside_a_crease_are_found() {
    let allowed = 1e-5;
    for back in [1e-4, 1e-3, 0.1] {
        let f = found_within(&turned_back_at(back, 1.0), 200_000);
        let [Finding::FacesCross { witness, depth, .. }] = &f.list[..] else {
            panic!("{back}: {:?} {:?}", f.list, f.undecided);
        };
        assert!(depth.lower() > allowed, "{back}: {depth:?}");
        assert!((witness.x + back).abs() < 1e-6 && witness.z.abs() < 1e-6);
    }
    let f = found_within(&turned_back_at(-10.0 * allowed, 1.0), 200_000);
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
}

/// A sheet folded nearly flat: one face on `z = 0` and one on the plane through the x axis at
/// `ANGLE` below it, both on the side `y < 0`, sharing a cubic edge 8 long along the x axis.
/// The edge bows aside to `+y` by up to `bump` over the parameters `[from, from + 0.75]` (its
/// x is its parameter): there the axis, where the planes meet, runs inside both faces, so they
/// cross, as deep as the edge stands off the axis. Off the axis by at most `ANGLE bump`, the
/// edge lies on both faces.
fn folded(bump: f64, from: f64) -> Brep {
    const ANGLE: f64 = 1e-3;
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    // Uniform knots 1/8 apart, clamped; each control point at its Greville abscissa, so the
    // curve's x is its parameter. A point whose basis lies wholly in `(from, from + 0.75)` is
    // moved aside.
    let (step, deg) = (0.125, 3);
    let inner: Vec<f64> = (1..64).map(|k| f64::from(k) * step).collect();
    let knots: Vec<f64> = [0.0; 4].into_iter().chain(inner).chain([8.0; 4]).collect();
    let pts: Vec<[f64; 3]> = (0..knots.len() - deg - 1)
        .map(|i| {
            let x = knots[i + 1..=i + deg].iter().sum::<f64>() / deg as f64;
            let aside = knots[i] > from && knots[i + deg + 1] < from + 0.75;
            [x, if aside { bump } else { 0.0 }, 0.0]
        })
        .collect();
    let edge = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(KnotVector::new(deg, knots).unwrap(), pts, None).unwrap(),
    ));
    let (c, sn) = (fmath::cos(ANGLE), fmath::sin(ANGLE));
    let (o, e) = (
        s.v(Point3::new(0.0, 0.0, 0.0)),
        s.v(Point3::new(8.0, 0.0, 0.0)),
    );
    let shared = s.edge(edge, 0.0, 8.0, [o, e]);
    let [a0, a8] = [0.0, 8.0].map(|x| s.v(Point3::new(x, -2.0, 0.0)));
    let [b0, b8] = [0.0, 8.0].map(|x| s.v(Point3::new(x, -2.0 * c, -2.0 * sn)));
    let flat = vec![
        s.line(a0, a8),
        s.line(a8, e),
        (shared.0, Sense::Reversed),
        s.line(o, a0),
    ];
    let tilted = vec![shared, s.line(e, b8), s.line(b8, b0), s.line(b0, o)];
    let plane =
        |n: Vec3| Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, Vec3::X).unwrap()));
    for (surface, uses) in [
        (plane(Vec3::Z), flat),
        (plane(Vec3::new(0.0, sn, -c)), tilted),
    ] {
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    s.d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// PF806: the folded sheet's crossing, where its edge bows off the axis between two of the
/// samples by which a branch is taken to follow it (an eighth of the edge apart, at whole x),
/// is found as where the bow reaches a sample; with no bow the faces meet only along the edge.
#[test]
fn a_crossing_beside_a_shared_edge_between_its_samples_is_found() {
    for (bump, from) in [(5e-4, 3.05), (5e-4, 2.6)] {
        let f = found(&folded(bump, from));
        assert!(
            f.list
                .iter()
                .any(|x| matches!(x, Finding::FacesCross { .. })),
            "bump {bump} from {from}: {:?} {:?}",
            f.list,
            f.undecided
        );
    }
    let f = found(&folded(0.0, 3.05));
    assert!(
        f.list.is_empty() && f.undecided.is_empty(),
        "{:?} {:?}",
        f.list,
        f.undecided
    );
}

/// A smooth joint whose flat face's box side runs past the shared edge (row PF1503) is banded
/// along the edge's stretch: walls that turn back without reaching the flat face are proved
/// clean within a small budget (asked whole, the pair ran along the joint's rim and spent
/// three hundred times as much), and walls that
/// cross a millimetre or a tenth of one from the edge are still found.
#[test]
fn a_smooth_joint_shorter_than_its_box_side_is_banded() {
    let allowed = 1e-5;
    // 529 units here; asked whole, the pair spent 163,843.
    let f = found_within(&turned_back_short(-0.1), 20_000);
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    for back in [1e-3, 0.1] {
        let f = found_within(&turned_back_short(back), 2_000_000);
        let [Finding::FacesCross { witness, depth, .. }] = &f.list[..] else {
            panic!("{back}: {:?} {:?}", f.list, f.undecided);
        };
        assert!(depth.lower() > allowed, "{back}: {depth:?}");
        assert!((witness.x + back).abs() < 1e-6 && witness.z.abs() < 1e-6);
    }
}

/// A flat wall on the plane `z = R` and the cylinder's wall leaving it smoothly along the
/// shared line `theta = 0`, `y` from 0 to 8, both as NURBS images. The flat wall runs on below
/// the line's start to `y = -1`, its side there on the joint's line; the round one steps down
/// to `y = -1` at `theta = 0.3`, so its box runs on below the start too.
fn smooth_joint_past_both_boxes() -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let rim = [0.0, 8.0].map(|y| s.v(at(R, 0.0, y)));
    let shared = s.line(rim[0], rim[1]);
    let flat = [(-3.0, -1.0), (0.0, -1.0), (-3.0, 8.0)].map(|(x, y)| s.v(Point3::new(x, y, R)));
    let flat = vec![
        s.line(flat[0], flat[1]),
        s.line(flat[1], rim[0]),
        shared,
        s.line(rim[1], flat[2]),
        s.line(flat[2], flat[0]),
    ];
    let step = 0.3;
    let low = [(step, 0.0), (step, -1.0), (1.0, -1.0), (1.0, 8.0)].map(|(t, y)| s.v(at(R, t, y)));
    let round_wall = vec![
        s.arc(0.0, 0.0, step, rim[0], low[0]),
        s.line(low[0], low[1]),
        s.arc(-1.0, step, 1.0, low[1], low[2]),
        s.line(low[2], low[3]),
        s.arc(8.0, 1.0, 0.0, low[3], rim[1]),
        (shared.0, Sense::Reversed),
    ];
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, R), Vec3::Z, Vec3::X).unwrap(),
    ));
    let cylinder =
        Surface::Cylinder(Cylinder::new(round(0.0), Length::from_mm(R), Sense::Forward).unwrap());
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    for (surface, uses) in [(plane, flat), (cylinder, round_wall)] {
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    twin(&s.d.finish(&doc).map_err(|u| u.cause).unwrap().0, |_| true)
}

/// Row PF2392: walls joined smoothly along a shared edge, both boxes running on past the edge's
/// start along the joint (a loft split at its knots, the next section's face trimmed short).
/// The bands are cut to the edge's stretch (row PF1503), so the round wall's strip past it is
/// asked against the flat one's whole box, where the two surfaces touch along the joint's line
/// for a millimetre. The intersector refused there (on a loft's spline walls the search ran
/// along the line until its budget ran out). The corner ball at the edge's start takes that
/// touch out of the asks, and the walls are proved clean.
#[test]
fn walls_joined_smoothly_past_both_boxes_are_clean() {
    let b = smooth_joint_past_both_boxes();
    let f = found_within(&b, 200_000);
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
}

/// The shared line's record in [`joint_off_its_line`]: a third of the allowance, so that the
/// least bound through the line on either side alone, `2 acc + acc'`, is `9.99e-6` against an
/// allowance of `1e-5`.
const JOINT_REC: f64 = 3.33e-6;

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

/// A flat wall on the plane `z = R` and the cylinder's wall leaving it smoothly along the
/// shared line `theta = 0`, `y` from 0 to 8, the line recorded [`JOINT_REC`] wide. The flat
/// wall runs on past the line's start to `x = 0.3` for `y` from -1 to 0, so its box holds the
/// line inside it (its band a tube, as a round's beside a corner fill's rib); the round one's
/// side along the line is its box's. Both as NURBS images, the round one's side then moved
/// `dip` up at `y = 0` and as far down at `y = 8`: its side lies within `dip` of the line and
/// crosses the flat wall's halfway along it (row PF5267, rig 1207's fill rib about the round).
fn joint_off_its_line(dip: f64) -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let rim = [0.0, 8.0].map(|y| s.v(at(R, 0.0, y)));
    let shared = s.line(rim[0], rim[1]);
    s.d.edge_mut(shared.0).unwrap().accuracy = recorded(JOINT_REC);
    let flat = [(-3.0, -1.0), (0.3, -1.0), (0.3, 0.0), (-3.0, 8.0)]
        .map(|(x, y)| s.v(Point3::new(x, y, R)));
    let flat = vec![
        s.line(flat[0], flat[1]),
        s.line(flat[1], flat[2]),
        s.line(flat[2], rim[0]),
        shared,
        s.line(rim[1], flat[3]),
        s.line(flat[3], flat[0]),
    ];
    let far = [0.0, 8.0].map(|y| s.v(at(R, 1.0, y)));
    let round_wall = vec![
        s.arc(0.0, 0.0, 1.0, rim[0], far[0]),
        s.line(far[0], far[1]),
        s.arc(8.0, 1.0, 0.0, far[1], rim[1]),
        (shared.0, Sense::Reversed),
    ];
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, R), Vec3::Z, Vec3::X).unwrap(),
    ));
    let cylinder =
        Surface::Cylinder(Cylinder::new(round(0.0), Length::from_mm(R), Sense::Forward).unwrap());
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    for (surface, uses) in [(plane, flat), (cylinder, round_wall)] {
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    let body = twin(&s.d.finish(&doc).map_err(|u| u.cause).unwrap().0, |_| true);
    // The round one's image is the rational one; its control points on the line are moved.
    let on_line = |p: &[f64; 3]| p[0].abs() < 1e-12 && (p[2] - R).abs() < 1e-12;
    let images: Vec<(FaceId, Surface)> = body
        .faces()
        .filter_map(|f| {
            let Surface::Nurbs(n) = f.surface() else {
                unreachable!()
            };
            n.weights()?;
            let moved = n.points().map(|p| {
                if on_line(p) {
                    [p[0], p[1], p[2] + dip * (1.0 - p[1] / 4.0)]
                } else {
                    *p
                }
            });
            let image = NurbsSurface::new(
                n.knot_vector(ParamAxis::U).clone(),
                n.knot_vector(ParamAxis::V).clone(),
                moved,
                n.weights().cloned(),
            )
            .unwrap();
            Some((f.id(), Surface::Nurbs(Arc::new(image))))
        })
        .collect();
    assert_eq!(images.len(), 1);
    let mut d = body.into_draft();
    for (id, s) in images {
        d.face_mut(id).unwrap().surface = s;
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Row PF5267: a smooth joint whose sides each lie within the line's record of it, but not
/// on each other: the round's side crosses the flat wall halfway along, `1e-6` above it at one
/// end and below at the other. No point of both faces lies deeper than the allowance into
/// both (a point deep in the flat wall is past the round's side, and the round leaves the
/// plane at second order), so the pair is clean. Each side alone bounds the bands at
/// `2 acc + acc'`, `9.99e-6` and its slack, past the allowance at every count, and the pair
/// was asked whole along the joint; the two depths bounded together (band module doc, "Both
/// sides at once") prove the bands at about `2 acc`.
#[test]
fn a_smooth_joint_whose_sides_cross_within_its_record_is_clean() {
    for dip in [0.0, 1e-6] {
        let f = found_within(&joint_off_its_line(dip), 1 << 22);
        assert!(f.is_clean(), "{dip}: {:?} {:?}", f.list, f.undecided);
    }
}

/// Row PF5267: the bands read both depths together, never a crossing away: walls that leave
/// their shared edge smoothly, recorded [`JOINT_REC`] wide, and cross a millimetre and a
/// tenth of one from it are still found, and walls that turn back without reaching the flat
/// one are clean.
#[test]
fn walls_crossing_beside_a_joint_recorded_near_the_allowance_are_found() {
    let allowed = 1e-5;
    let with_record = |b: Brep| {
        let e = b.edges().find(|e| e.uses().count() == 2).unwrap().id();
        let mut d = b.edit();
        d.edge_mut(e).unwrap().accuracy = recorded(JOINT_REC);
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    };
    let f = found_within(&with_record(turned_back_short(-0.1)), 1 << 22);
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
    for back in [1e-3, 0.1] {
        let f = found_within(&with_record(turned_back_short(back)), 1 << 22);
        let [Finding::FacesCross { witness, depth, .. }] = &f.list[..] else {
            panic!("{back}: {:?} {:?}", f.list, f.undecided);
        };
        assert!(depth.lower() > allowed, "{back}: {depth:?}");
        assert!(
            (witness.x + back).abs() < 1e-5 && witness.z.abs() < 1e-5,
            "{witness:?}"
        );
    }
}

/// Row PF7236, the control: a frustum and a rod side by side that run into each other by little more
/// than the resolution, two solids of one body. Their walls cross, at `atan` of the frustum's slope, and
/// the lens they share is as narrow across as the asks that a crossing is told from one surface in; both
/// walls run `sink` deep into the other at the frustum's foot, and the crossing is found.
#[test]
fn a_frustum_and_a_rod_a_hair_into_each_other_cross() {
    use scx_testkit::bodies::made;
    let mm = Length::from_mm;
    let doc = Document::default();
    let up = |x: f64, z: f64, turn: f64| {
        Frame::new(
            Point3::new(x, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
        )
        .unwrap()
    };
    for (top, rise) in [(4.0, 1.0), (2.0, 0.3), (4.5, 2.0)] {
        for sink in [2e-5, 1e-4, 1e-3] {
            for turns in [[1.0, 1.0], [1e-3, -5e-4]] {
                let cone = made::cone(&up(0.0, 0.0, turns[0]), [mm(5.0), mm(top)], mm(rise), &doc);
                let turn = PI + turns[1];
                let rod = made::cylinder(&up(10.0 - sink, -5.0, turn), mm(5.0), mm(10.0), &doc);
                let (cone, rod) = (cone.unwrap().body, rod.unwrap().body);
                let (both, _) = scx_brep::compound(&[&cone, &rod], &doc).unwrap();
                let f = found(&both);
                let tag = format!("{top} {sink:e} {turns:?}");
                let kind = |f: &FaceId| both.face(*f).unwrap().surface();
                let crossing = f.list.iter().find_map(|x| match x {
                    Finding::FacesCross {
                        a,
                        b,
                        witness,
                        depth,
                        ..
                    } if matches!(kind(a), Surface::Cone(_))
                        && matches!(kind(b), Surface::Cylinder(_)) =>
                    {
                        Some((*witness, *depth))
                    }
                    _ => None,
                });
                let Some((w, depth)) = crossing else {
                    panic!("{tag}: {:?} {:?}", f.list, f.undecided);
                };
                // the point is on both walls, between the foot and where the lens closes
                let slope = (5.0 - top) / rise;
                let off = fmath::hypot(w.x, w.y) - (5.0 - slope * w.z);
                let off_rod = fmath::hypot(w.x - (10.0 - sink), w.y) - 5.0;
                assert!(off.abs() < 1e-6 && off_rod.abs() < 1e-6, "{tag}: {w:?}");
                assert!(w.z > 0.0 && w.z < 1.001 * sink / slope, "{tag}: {w:?}");
                assert!(depth.lower() > 1e-5, "{tag}: {depth:?}");
            }
        }
    }
}

/// [`sheet`] with the wall a ball about the origin, its poles on the `y` axis: the wall runs up
/// to the pole at `y = R`, so its net has a side drawn to one point (row `PF7719`). The plane's
/// circle is the ball's equator, the one the cylinder has there.
fn ball_sheet(open: Option<([f64; 2], f64)>) -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let on = |theta: f64, phi: f64| at(R * fmath::cos(phi), theta, R * fmath::sin(phi));
    let (p0, p1) = (s.v(on(0.0, 0.0)), s.v(on(ARC, 0.0)));
    let shared = s.arc(0.0, 0.0, ARC, p0, p1);

    let centre = s.v(Point3::new(0.0, 0.0, 0.0));
    let mut ring = vec![p0, centre];
    if let Some(([o0, o1], out)) = open {
        ring.extend([(out, o1), (out, o0), (1.0, o0), (1.0, ARC)].map(|(r, t)| s.v(at(r, t, 0.0))));
    }
    ring.push(p1);
    let mut flat: Vec<_> = ring.windows(2).map(|w| s.line(w[0], w[1])).collect();
    flat.push((shared.0, Sense::Reversed));
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap(),
    ));

    // From the arc's end over the ball to the pole, by meridians and circles about `y`.
    const TOP: f64 = PI / 2.0;
    let mut corners = vec![(ARC, 0.0)];
    if let Some(([o0, o1], _)) = open {
        corners.extend([(ARC, 0.5), (o0, 0.5), (o0, -0.5), (o1, -0.5), (o1, TOP)]);
    } else {
        corners.push((ARC, TOP));
    }
    let pole = s.v(Point3::new(0.0, R, 0.0));
    let meridian = |s: &mut Sheet, t: f64, f: [f64; 2], ends: [VertexId; 2]| {
        let out = Vec3::new(fmath::sin(t), 0.0, fmath::cos(t));
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), out.cross(Vec3::Y), out).unwrap();
        let c = Curve::Circle(Circle::new(frame, Length::from_mm(R), Sense::Forward).unwrap());
        if f[0] < f[1] {
            s.edge(c, f[0], f[1], ends)
        } else {
            (s.edge(c, f[1], f[0], [ends[1], ends[0]]).0, Sense::Reversed)
        }
    };
    let mut wall = vec![shared];
    let mut from = p1;
    for w in corners.windows(2) {
        let ((t0, f0), (t1, f1)) = (w[0], w[1]);
        let to = if f1 == TOP { pole } else { s.v(on(t1, f1)) };
        wall.push(if t0 == t1 {
            meridian(&mut s, t0, [f0, f1], [from, to])
        } else {
            let (r, y) = (R * fmath::cos(f0), R * fmath::sin(f0));
            let c = Circle::new(round(y), Length::from_mm(r), Sense::Forward).unwrap();
            s.edge(Curve::Circle(c), t0, t1, [from, to])
        });
        from = to;
    }
    let tip = s.d.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [pole; 2]));
    wall.push((tip.unwrap(), Sense::Forward));
    wall.push(meridian(&mut s, 0.0, [TOP, 0.0], [pole, p0]));
    let ball = Surface::Sphere(
        scx_surface::Sphere::new(round(0.0), Length::from_mm(R), Sense::Forward).unwrap(),
    );
    for (surface, uses) in [(plane, flat), (ball, wall)] {
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    let round = |s: &Surface| matches!(s, Surface::Sphere(_));
    twin(&s.d.finish(&doc).map_err(|u| u.cause).unwrap().0, round)
}

/// Row `PF7719`: a ball's net asked as its sphere against a plane still crosses it where both
/// faces run on past the arc they share, as deep as the cylinder does, and is clean where
/// neither does.
#[test]
fn a_balls_net_crosses_a_plane_past_the_arc_they_share() {
    let closed = ball_sheet(None);
    sound(&closed);
    let f = found(&closed);
    assert!(
        f.is_clean() && f.undecided.is_empty(),
        "{:?} {:?}",
        f.list,
        f.undecided
    );
    for (open, out) in [
        ([1.0, 1.4], 3.0),
        ([0.7, 1.4], 2.6),
        ([ARC + 1e-3, ARC + 3e-3], 2.2),
    ] {
        crossing_of(&ball_sheet(Some((open, out))), open);
    }
}

/// A patch of the cylinder of radius 5 about `z`, `turn` round it from the `x` axis and `high` up
/// it from `z = 0`, and one of the ball of radius 1 about `(5, 0, 0)`, from 1 to 2.2 radians round
/// its own `z` axis and from its equator to its pole: no edge shared, the ball a net, the wall one
/// where `net` says so. A flat face in `z = 0` between their lower arcs makes them one shell.
fn wall_and_ball(turn: [f64; 2], high: f64, net: bool) -> Brep {
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let level = |c: Point3, r: f64| {
        let frame = Frame::new(c, Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    };
    let ([a0, a1], [z0, z1], [t0, t1]) = (turn, [0.0, high], [1.0, 2.2]);

    let on = |a: f64, z: f64| Point3::new(5.0 * fmath::cos(a), 5.0 * fmath::sin(a), z);
    let q = [(a0, z0), (a1, z0), (a1, z1), (a0, z1)].map(|(a, z)| s.v(on(a, z)));
    let up = |z: f64| level(Point3::new(0.0, 0.0, z), 5.0);
    let wall = vec![
        s.edge(up(z0), a0, a1, [q[0], q[1]]),
        s.line(q[1], q[2]),
        (s.edge(up(z1), a0, a1, [q[3], q[2]]).0, Sense::Reversed),
        s.line(q[3], q[0]),
    ];
    let foot = wall[0].0;
    let cylinder = Cylinder::new(
        Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(5.0),
        Sense::Forward,
    );

    let centre = Point3::new(5.0, 0.0, 0.0);
    let out = |t: f64| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0);
    let (p0, p1) = (s.v(centre + out(t0)), s.v(centre + out(t1)));
    let pole = s.v(centre + Vec3::Z);
    let meridian = |s: &mut Sheet, t: f64, from: VertexId| {
        let frame = Frame::new(centre, out(t).cross(Vec3::Z), out(t)).unwrap();
        let c = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        s.edge(Curve::Circle(c), 0.0, PI / 2.0, [from, pole])
    };
    let mut cap = vec![s.edge(level(centre, 1.0), t0, t1, [p0, p1])];
    cap.push(meridian(&mut s, t1, p1));
    let tip = s.d.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [pole; 2]));
    cap.push((tip.unwrap(), Sense::Forward));
    cap.push((meridian(&mut s, t0, p0).0, Sense::Reversed));
    let ball = scx_surface::Sphere::new(
        Frame::new(centre, Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(1.0),
        Sense::Forward,
    );

    let flat = vec![
        (foot, Sense::Reversed),
        s.line(q[0], p1),
        (cap[0].0, Sense::Reversed),
        s.line(p0, q[1]),
    ];
    let plane = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Z, Vec3::X).unwrap());

    for (surface, uses) in [
        (Surface::Plane(plane), flat),
        (Surface::Cylinder(cylinder.unwrap()), wall),
        (Surface::Sphere(ball.unwrap()), cap),
    ] {
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    let pick =
        |s: &Surface| matches!(s, Surface::Sphere(_)) || net && matches!(s, Surface::Cylinder(_));
    twin(&s.d.finish(&doc).map_err(|u| u.cause).unwrap().0, pick)
}

/// Row `PF7719`: a ball's net asked as its sphere against a wall. The two surfaces meet at the
/// height `z^2 = 1 - 50 (1 - cos a)`, `a` round the wall, a little more than a quarter turn round
/// the ball from the `x` axis: a crossing where both patches run over it, up to the pole too, and
/// none where either stops short of it.
#[test]
fn a_balls_net_crosses_a_wall_where_both_run_over_their_curve() {
    for net in [false, true] {
        for (turn, high) in [
            ([0.04, 0.12], 2.0),
            ([-0.04, 0.04], 2.0),
            ([0.1, 0.103], 0.9),
        ] {
            let b = wall_and_ball(turn, high, net);
            sound(&b);
            let f = found(&b);
            let [Finding::FacesCross { witness: w, .. }] = &f.list[..] else {
                panic!("{net} {turn:?}: {:?} {:?}", f.list, f.undecided);
            };
            let a = fmath::atan2(w.y, w.x);
            assert!((fmath::hypot(w.x, w.y) - 5.0).abs() < 1e-5, "{w:?}");
            assert!(((*w - Point3::new(5.0, 0.0, 0.0)).length() - 1.0).abs() < 1e-5);
            assert!(turn[0] < a && a < turn[1], "{w:?}");
        }
        for (turn, high) in [([0.04, 0.12], 0.55), ([-0.12, -0.04], 2.0)] {
            let b = wall_and_ball(turn, high, net);
            let f = found(&b);
            assert!(
                f.is_clean() && f.undecided.is_empty(),
                "{net} {turn:?} {high:?}: {:?} {:?}",
                f.list,
                f.undecided
            );
        }
    }
}

/// Where a joint of [`arc_joint`] ends short of its walls' boxes, and what the upper wall does
/// past an end of it.
#[derive(Clone, Copy, Debug)]
struct PastEnd {
    /// The angles the shared arc runs between, inside the walls' `0.2` to `1.4`.
    arc: [f64; 2],
    /// Where the upper wall dips through the lower one, in angle.
    dip: Option<[f64; 2]>,
    /// The angle both walls are turned about the axis by: at 5.5 the arc runs over
    /// the lower wall's seam, at a whole turn.
    turn: f64,
    /// Whether the shared arc runs against its angle.
    reversed: bool,
}

/// Two walls of the cylinder of radius [`R`] about the y axis, below and above `y = 0`, joined
/// smoothly along an arc of the circle there; both run on past both ends of the arc, the lower one
/// stepped a ten-thousandth down there. The upper wall is a net. Over `dip` it leaves `y = 0` outward and down, comes back through the lower
/// wall and goes up inside it, so the two cross there, and nowhere else.
fn arc_joint(p: PastEnd) -> Brep {
    const STEP: f64 = 1e-4;
    const FAR: [f64; 2] = [0.2, 1.4];
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let turned = Vec3::new(fmath::sin(p.turn), 0.0, fmath::cos(p.turn));
    let circle = |y: f64, sense| {
        let f = Frame::new(Point3::new(0.0, y, 0.0), Vec3::Y, turned).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(R), sense).unwrap())
    };
    let on = |t: f64, y: f64| at(R, t + p.turn, y);
    let arc = |s: &mut Sheet, y: f64, t: [f64; 2], v: [VertexId; 2]| {
        s.edge(circle(y, Sense::Forward), t[0], t[1], v)
    };
    let back = |e: (EdgeId, Sense)| (e.0, e.1.reversed());
    let ends = p.arc.map(|t| s.v(on(t, 0.0)));
    let shared = if p.reversed {
        let c = circle(0.0, Sense::Reversed);
        back(s.edge(c, -p.arc[1], -p.arc[0], [ends[1], ends[0]]))
    } else {
        arc(&mut s, 0.0, p.arc, ends)
    };
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let wall = Cylinder::new(round(0.0), Length::from_mm(R), Sense::Forward).unwrap();
    let wall = Surface::Cylinder(wall);
    let mut faces = Vec::new();
    for (far, step) in [(-2.0, STEP), (3.0, 0.0)] {
        let out = FAR.map(|t| s.v(on(t, -step)));
        let rim = FAR.map(|t| s.v(on(t, far)));
        let mut foot = ends;
        let mut uses = vec![shared];
        if step > 0.0 {
            foot = p.arc.map(|t| s.v(on(t, -step)));
            uses.insert(0, s.line(foot[0], ends[0]));
            uses.push(s.line(ends[1], foot[1]));
        }
        uses.insert(0, arc(&mut s, -step, [FAR[0], p.arc[0]], [out[0], foot[0]]));
        uses.push(arc(&mut s, -step, [p.arc[1], FAR[1]], [foot[1], out[1]]));
        uses.push(s.line(out[1], rim[1]));
        uses.push(back(arc(&mut s, far, FAR, rim)));
        uses.push(s.line(rim[0], out[0]));
        if faces.is_empty() {
            uses = uses.into_iter().rev().map(back).collect();
        }
        let loops = s.d.exact_loops(&wall, &[uses], &doc).unwrap();
        let rec = FaceRecord::new(wall.clone(), [shell, shell], loops);
        faces.push(s.d.add_face(rec).unwrap());
    }
    let body = s.d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let upper = body.face(faces[1]).unwrap();
    let bx = upper.uv_box().unwrap();
    let Surface::Cylinder(c) = &wall else {
        unreachable!()
    };
    let mut net = wall.to_nurbs(&bx).unwrap();
    if let Some(dip) = p.dip {
        let u = dip.map(|t| {
            let whole = c.arcs().parameter(2.0 * PI);
            let at = c.arcs().parameter(t + p.turn);
            [at, at - whole]
                .into_iter()
                .find(|x| bx.x_min() < *x && *x < bx.x_max())
                .unwrap()
        });
        for (axis, t, times) in [
            (ParamAxis::U, u[0], 2),
            (ParamAxis::U, u[1], 2),
            (ParamAxis::V, 0.1, 1),
            (ParamAxis::V, 0.2, 1),
        ] {
            net = net.insert_knot(axis, t, times).unwrap();
        }
        let h = dip[1] - dip[0];
        let mut moved = 0;
        let mid = (dip[0] + dip[1]) / 2.0 + p.turn;
        let points = net.points().map(|q| {
            let theta = fmath::atan2(q[0], q[2]);
            let same = fmath::cos(theta - mid) > fmath::cos(0.4 * h);
            let level = [0.1, 0.2].iter().position(|y| (q[1] - y).abs() < 1e-9);
            match level {
                Some(k) if same => {
                    moved += 1;
                    let (r, y) = [(1.0 + h, -0.1 - 2.0 * h), (1.0 - 2.0 * h, -0.2 - 3.0 * h)][k];
                    [q[0] * r, y, q[2] * r]
                }
                _ => *q,
            }
        });
        assert_eq!(moved, 2);
        net = net.with_points(points).unwrap();
    }
    let mut d = body.into_draft();
    d.face_mut(faces[1]).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Row PF9284: the bands of a smooth joint end with its arc, and what lies past the arc is asked:
/// walls that cross from one, two or ten zones past either end of it are never passed as clean,
/// whichever way the arc runs, on a wall that runs over its cylinder's seam too; and the search
/// does not run along the joint (over 10,000 units where the bands were not proved, the walls
/// turned by 0). Nearest the corner the intersector may still leave the pair open.
#[test]
fn walls_that_cross_just_past_a_smooth_joints_end_are_not_passed() {
    let arc = [0.5, 1.1];
    let mut seen = 0;
    for turn in [0.0, 0.7, 2.5, 5.5] {
        for reversed in [false, true] {
            let joint = |dip| {
                let p = PastEnd {
                    arc,
                    dip,
                    turn,
                    reversed,
                };
                (found_within(&arc_joint(p), 2_000_000), p)
            };
            let (f, p) = joint(None);
            assert!(f.list.is_empty() && f.undecided.is_empty(), "{p:?}: {f:?}");
            for zones in [1.0, 2.0, 10.0] {
                let d = zones * 1e-5 / R;
                for len in [0.02, 0.2] {
                    for dip in [
                        [arc[1] + d, arc[1] + d + len],
                        [arc[0] - d - len, arc[0] - d],
                    ] {
                        let (f, p) = joint(Some(dip));
                        assert!(!f.is_clean(), "{p:?}");
                        assert!(f.list.len() + f.undecided.len() == 1, "{p:?}: {f:?}");
                        let open = f.list.is_empty();
                        assert!(!open || f.spent.work < 2_000, "{p:?}: {}", f.spent.work);
                        if let [Finding::FacesCross { witness, .. }] = &f.list[..] {
                            let t = fmath::atan2(witness.x, witness.z) - turn;
                            let t = fmath::atan2(fmath::sin(t), fmath::cos(t));
                            assert!(dip[0] < t && t < dip[1] && witness.y < 0.0, "{p:?} {t}");
                            seen += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(seen >= 20, "{seen}");
}

/// Two faces that share a curved edge: a plane, and a net collapsed to a point at the edge's
/// start whose rows all leave along the edge. Across the edge the net rises, folds back over the
/// plane and ends in a flap at height `h` over it, growing with the square of the distance from the
/// point.
fn flap(h: f64) -> Brep {
    const T: f64 = 1.0 / 3.0;
    let doc = Document::default();
    let mut s = Sheet { d: Draft::new() };
    let shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let cubic = || KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap();
    let across = || {
        KnotVector::new(
            3,
            [vec![0.0; 4], vec![0.25, 0.5, 0.75], vec![1.0; 4]].concat(),
        )
        .unwrap()
    };
    // Off the edge along `y`, and up: the last span lies level at `h`.
    let section = [
        [0.0, 0.0],
        [0.1, 0.1],
        [0.15, 0.3],
        [-0.1, h],
        [-0.2, h],
        [-0.3, h],
        [-0.4, h],
    ];
    // Along the edge: `x` runs evenly, all else as the square of it (nearly: `u^2 (1 + ..)`).
    let grow = [0.0, 0.0, T, 1.0];
    let along = |j: usize| -> Vec<[f64; 3]> {
        let [y, z] = section[j];
        (0..4)
            .map(|k| [T * k as f64, (0.3 + y) * grow[k], z * grow[k]])
            .collect()
    };
    let curve = |points: Vec<[f64; 3]>, knots: KnotVector| {
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    };
    let v0 = s.v(Point3::new(0.0, 0.0, 0.0));
    let v1 = s.v(Point3::new(1.0, 0.3, 0.0));
    let shared = s.edge(curve(along(0), cubic()), 0.0, 1.0, [v0, v1]);

    let far = [[1.4, 0.3], [1.4, -1.0], [-0.4, -1.0], [-0.4, 0.0]]
        .map(|[x, y]| s.v(Point3::new(x, y, 0.0)));
    let ring = [v1, far[0], far[1], far[2], far[3], v0];
    let mut flat = vec![shared];
    flat.extend(ring.windows(2).map(|w| s.line(w[0], w[1])));
    let flat = flat
        .iter()
        .rev()
        .map(|&(e, _)| (e, Sense::Reversed))
        .collect();
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
    ));

    let columns: Vec<_> = (0..7).map(along).collect();
    let rows: Vec<Vec<[f64; 3]>> = (0..4)
        .map(|k| columns.iter().map(|c| c[k]).collect())
        .collect();
    let end = s.v(Point3::new(1.0, -0.1, h));
    let outer = s.edge(curve(rows[3].clone(), across()), 0.0, 1.0, [v1, end]);
    let last = s.edge(curve(along(6), cubic()), 0.0, 1.0, [v0, end]);
    let tip = EdgeGeom::new(EdgeShape::Collapsed, [v0; 2]);
    let tip = (s.d.add_edge(tip).unwrap(), Sense::Forward);
    let net = Net::new(4, 7, rows.concat()).unwrap();
    let wing = NurbsSurface::new(cubic(), across(), net, None).unwrap();
    let wing = Surface::Nurbs(Arc::new(wing));
    for (surface, uses) in [
        (plane, flat),
        (wing, vec![shared, outer, (last.0, Sense::Reversed), tip]),
    ] {
        let loops = s.d.exact_loops(&surface, &[uses], &doc).unwrap();
        s.d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    s.d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Row `PF10001`: the cells beside a net's collapsed end (`parted::Joint`) never clear a crossing
/// further along: a flap that dips under the plane is found, by any depth, and one that stays
/// over it is clean.
#[test]
fn a_flap_folded_back_through_its_partner_past_a_collapsed_end_is_found() {
    for h in [1e-2, 3e-5] {
        let f = found(&flap(h));
        assert!(
            f.is_clean() && f.undecided.is_empty(),
            "{h}: {:?} {:?}",
            f.list,
            f.undecided
        );
    }
    for h in [-3e-5, -1e-2] {
        let f = found(&flap(h));
        let [Finding::FacesCross { witness: w, .. }] = &f.list[..] else {
            panic!("{h}: {:?} {:?}", f.list, f.undecided);
        };
        assert!(w.z.abs() < 1e-5 && w.y < 0.3 * w.x * w.x, "{h}: {w:?}");
    }
}
