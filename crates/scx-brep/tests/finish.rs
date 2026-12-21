// Written for solidcorex. Apache-2.0.
//! `Draft::finish` against valid and broken bodies: valid ones finish, and each broken
//! invariant is refused with its cause, the same cause on every run and the lowest one
//! where there are several.
//!
//! The structure check is held to the plain-data oracle in `scx_testkit::topology` (research
//! 63 T7): on every body here, `finish` refuses the structure exactly when the oracle finds
//! a violation, and the cause is among the violations it finds.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, Fin, FinishCause,
    GeometryCause, LoopRecord, RegionId, ShellId, ShellRecord, StructureCause, UseGeom, VertexId,
    VertexRecord,
};
use scx_curve::{AngleLine2, Circle, Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, pcurve_of};
use scx_testkit::topology::{self, Violation};

fn tol() -> Resolution {
    Resolution::new(Length::from_mm(2e-9)).unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn pcurve(edge: &Curve, interval: Extent1d, surface: &Surface) -> UseGeom {
    UseGeom::Pcurve {
        curve: pcurve_of(edge, surface, interval, tol()).unwrap(),
        interval,
    }
}

/// The same pcurve one period `du` along `u`: the other side of a seam.
fn shifted(geom: &UseGeom, du: f64) -> UseGeom {
    let UseGeom::Pcurve { curve, interval } = geom else {
        panic!("not a pcurve");
    };
    let curve = match curve {
        Curve2::Line(l) => {
            let mut o = l.origin();
            o += Vec2::new(du, 0.0);
            Curve2::Line(Line2::new(o, l.direction()).unwrap())
        }
        Curve2::AngleLine(a) => Curve2::AngleLine(
            AngleLine2::new(
                a.arcs(),
                a.axis(),
                a.start(),
                a.sense(),
                a.other() + du,
                a.rate(),
            )
            .unwrap(),
        ),
        other => panic!("no shift for {other:?}"),
    };
    UseGeom::Pcurve {
        curve,
        interval: *interval,
    }
}

/// The pcurve `(u0 + rate t, v)` over `interval`.
fn uv_line(u0: f64, v: f64, du: f64, dv: f64, interval: Extent1d) -> UseGeom {
    UseGeom::Pcurve {
        curve: Curve2::Line(Line2::new(Point2::new(u0, v), Vec2::new(du, dv)).unwrap()),
        interval,
    }
}

fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

fn curve_edge(d: &mut Draft, curve: &Curve, interval: Extent1d, ends: [VertexId; 2]) -> EdgeId {
    let shape = EdgeShape::Curve {
        curve: curve.clone(),
        interval,
    };
    d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
}

fn collapsed_edge(d: &mut Draft, at: VertexId) -> EdgeId {
    d.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [at, at]))
        .unwrap()
}

fn vertex(d: &mut Draft, x: f64, y: f64, z: f64) -> VertexId {
    d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
        .unwrap()
}

/// The shells of a one-solid body: the outside's, then the solid's.
fn solid_shells(d: &mut Draft) -> [ShellId; 2] {
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    [outer, inner]
}

/// The block `[x0, x0 + 1] x [0, 1]^2` between `shells`, each face's front outward.
fn add_block(d: &mut Draft, shells: [ShellId; 2], x0: f64) -> Vec<FaceId> {
    let corner = |i: usize| {
        [
            x0 + (i & 1) as f64,
            ((i >> 1) & 1) as f64,
            ((i >> 2) & 1) as f64,
        ]
    };
    let p = |i: usize| {
        let [x, y, z] = corner(i);
        Point3::new(x, y, z)
    };
    let vertices: Vec<VertexId> = (0..8)
        .map(|i| d.add_vertex(VertexRecord::new(p(i))).unwrap())
        .collect();
    let unit = ext(0.0, 1.0);
    let mut edges: Vec<((usize, usize), EdgeId, Curve)> = Vec::new();
    let mut faces = Vec::new();
    for axis in 0..3 {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        for side in 0..2 {
            let mut n = [0.0; 3];
            n[axis] = if side == 1 { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[u] = 1.0;
            let mut o = [x0, 0.0, 0.0];
            o[axis] += side as f64;
            let frame = Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(n[0], n[1], n[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap();
            let surface = Surface::Plane(Plane::new(frame));
            let mut ring: Vec<usize> = [(0, 0), (1, 0), (1, 1), (0, 1)]
                .iter()
                .map(|&(a, b)| (side << axis) | (a << u) | (b << v))
                .collect();
            if side == 0 {
                ring.reverse();
            }
            let mut uses = Vec::new();
            for k in 0..4 {
                let (a, b) = (ring[k], ring[(k + 1) % 4]);
                let key = (a.min(b), a.max(b));
                let found = edges.iter().find(|(k, _, _)| *k == key);
                let (edge, curve) = if let Some((_, e, c)) = found {
                    (*e, c.clone())
                } else {
                    let c = line(p(key.0), p(key.1));
                    let e = curve_edge(d, &c, unit, [vertices[key.0], vertices[key.1]]);
                    edges.push((key, e, c.clone()));
                    (e, c)
                };
                let sense = if a < b {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                uses.push(EdgeUse::new(edge, sense, pcurve(&curve, unit, &surface)));
            }
            faces.push(
                d.add_face(FaceRecord::new(
                    surface,
                    shells,
                    vec![LoopRecord::new(uses)],
                ))
                .unwrap(),
            );
        }
    }
    faces
}

fn block() -> (Draft, Vec<FaceId>) {
    let mut d = Draft::new();
    let shells = solid_shells(&mut d);
    let faces = add_block(&mut d, shells, 0.0);
    (d, faces)
}

/// A closed cylinder of radius 1 about z from 0 to 2, its circles and side running
/// `turns` times round.
struct Cyl {
    d: Draft,
    side: FaceId,
    bottom_cap: FaceId,
    bottom: VertexId,
}

fn cylinder(turns: f64) -> Cyl {
    let mut d = Draft::new();
    let [outer, inner] = solid_shells(&mut d);
    let r = Length::from_mm(1.0);
    let bottom = vertex(&mut d, 1.0, 0.0, 0.0);
    let top = vertex(&mut d, 1.0, 0.0, 2.0);
    let round = ext(0.0, TAU * turns);
    let circle = |z: f64| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(frame, r, Sense::Forward).unwrap())
    };
    let (c0, c1) = (circle(0.0), circle(2.0));
    let e0 = curve_edge(&mut d, &c0, round, [bottom, bottom]);
    let e1 = curve_edge(&mut d, &c1, round, [top, top]);
    let seam_curve = line(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 2.0));
    let seam = curve_edge(&mut d, &seam_curve, ext(0.0, 1.0), [bottom, top]);
    let surface = Surface::Cylinder(Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap());
    let seam_at = |u: f64| uv_line(u, 0.0, 0.0, 2.0, ext(0.0, 1.0));
    let wall = vec![
        EdgeUse::new(e0, Sense::Forward, pcurve(&c0, round, &surface)),
        EdgeUse::new(seam, Sense::Forward, seam_at(TAU * turns)),
        EdgeUse::new(e1, Sense::Reversed, pcurve(&c1, round, &surface)),
        EdgeUse::new(seam, Sense::Reversed, seam_at(0.0)),
    ];
    let side = d
        .add_face(FaceRecord::new(
            surface,
            [outer, inner],
            vec![LoopRecord::new(wall)],
        ))
        .unwrap();
    let mut caps = Vec::new();
    for (z, normal, circle, e, sense) in [
        (0.0, -1.0, &c0, e0, Sense::Reversed),
        (2.0, 1.0, &c1, e1, Sense::Forward),
    ] {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, normal),
            Vec3::X,
        )
        .unwrap();
        let cap = Surface::Plane(Plane::new(frame));
        let lp = LoopRecord::new(vec![EdgeUse::new(e, sense, pcurve(circle, round, &cap))]);
        caps.push(
            d.add_face(FaceRecord::new(cap, [outer, inner], vec![lp]))
                .unwrap(),
        );
    }
    Cyl {
        d,
        side,
        bottom_cap: caps[0],
        bottom,
    }
}

/// The unit sphere about the origin: one face, bounded by a meridian seam used twice and
/// the two poles' collapsed edges.
struct Ball {
    d: Draft,
    shells: [ShellId; 2],
    seam: EdgeId,
    south: EdgeId,
    north: EdgeId,
}

/// The sphere's loop, counter-clockwise round `[0, 1]^2` in uv seen from outside: the
/// south pole's line, up the seam at `u = 1`, back along the north pole's line, down the
/// seam at `u = 0`.
fn ball_loop(ball: &Ball, seam_geom: &UseGeom) -> Vec<EdgeUse> {
    let unit = ext(0.0, 1.0);
    vec![
        EdgeUse::new(
            ball.south,
            Sense::Forward,
            uv_line(0.0, 0.0, 1.0, 0.0, unit),
        ),
        EdgeUse::new(ball.seam, Sense::Forward, shifted(seam_geom, 1.0)),
        EdgeUse::new(
            ball.north,
            Sense::Reversed,
            uv_line(0.0, 1.0, 1.0, 0.0, unit),
        ),
        EdgeUse::new(ball.seam, Sense::Reversed, seam_geom.clone()),
    ]
}

fn sphere_surface() -> Surface {
    Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap())
}

/// The seam, `x = cos t, z = sin t` for `t` in `[-pi/2, pi/2]`, and its pcurve at `u = 0`.
fn meridian() -> (Curve, Extent1d, UseGeom) {
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let c = Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
    let over = ext(-FRAC_PI_2, FRAC_PI_2);
    let g = pcurve(&c, over, &sphere_surface());
    (c, over, g)
}

fn sphere_parts() -> Ball {
    let mut d = Draft::new();
    let shells = solid_shells(&mut d);
    let s = vertex(&mut d, 0.0, 0.0, -1.0);
    let n = vertex(&mut d, 0.0, 0.0, 1.0);
    let (c, over, _) = meridian();
    let seam = curve_edge(&mut d, &c, over, [s, n]);
    let south = collapsed_edge(&mut d, s);
    let north = collapsed_edge(&mut d, n);
    Ball {
        d,
        shells,
        seam,
        south,
        north,
    }
}

fn sphere() -> (Ball, FaceId) {
    let mut ball = sphere_parts();
    let (_, _, g) = meridian();
    let lp = ball_loop(&ball, &g);
    let face = ball
        .d
        .add_face(FaceRecord::new(
            sphere_surface(),
            ball.shells,
            vec![LoopRecord::new(lp)],
        ))
        .unwrap();
    (ball, face)
}

/// A cone of base radius 1 at `z = 0` narrowing to its apex at `(0, 0, 1)`, closed by a
/// base disc: the apex a collapsed edge, a generator the seam.
fn cone() -> Draft {
    let mut d = Draft::new();
    let [outer, inner] = solid_shells(&mut d);
    let b = vertex(&mut d, 1.0, 0.0, 0.0);
    let a = vertex(&mut d, 0.0, 0.0, 1.0);
    let r = Length::from_mm(1.0);
    let round = ext(0.0, TAU);
    let base = Curve::Circle(Circle::new(Frame::WORLD, r, Sense::Forward).unwrap());
    let generator = line(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 0.0, 1.0));
    let unit = ext(0.0, 1.0);
    let e_base = curve_edge(&mut d, &base, round, [b, b]);
    let e_gen = curve_edge(&mut d, &generator, unit, [b, a]);
    let apex = collapsed_edge(&mut d, a);
    let surface = Surface::Cone(Cone::new(Frame::WORLD, r, -FRAC_PI_4, Sense::Forward).unwrap());
    let seam = pcurve(&generator, unit, &surface);
    let wall = vec![
        EdgeUse::new(e_base, Sense::Forward, pcurve(&base, round, &surface)),
        EdgeUse::new(e_gen, Sense::Forward, shifted(&seam, 1.0)),
        EdgeUse::new(apex, Sense::Reversed, uv_line(0.0, 1.0, 1.0, 0.0, unit)),
        EdgeUse::new(e_gen, Sense::Reversed, seam),
    ];
    d.add_face(FaceRecord::new(
        surface,
        [outer, inner],
        vec![LoopRecord::new(wall)],
    ))
    .unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Z, Vec3::X).unwrap();
    let cap = Surface::Plane(Plane::new(frame));
    let lp = LoopRecord::new(vec![EdgeUse::new(
        e_base,
        Sense::Reversed,
        pcurve(&base, round, &cap),
    )]);
    d.add_face(FaceRecord::new(cap, [outer, inner], vec![lp]))
        .unwrap();
    d
}

/// The draft's incidence as the oracle's plain data.
fn incidence(d: &Draft) -> topology::Body {
    fn put<T>(table: &mut Vec<Option<T>>, i: usize, x: T) {
        if table.len() <= i {
            table.resize_with(i + 1, || None);
        }
        table[i] = Some(x);
    }
    let mut b = topology::Body::default();
    for r in d.regions() {
        put(&mut b.regions, r.id().index(), r.is_solid());
    }
    for s in d.shells() {
        let rec = s.record();
        let shell = topology::Shell {
            region: rec.region.index(),
            wires: rec.wires.iter().map(|e| e.index()).collect(),
            lone: rec.lone_vertices.iter().map(|v| v.index()).collect(),
        };
        put(&mut b.shells, s.id().index(), shell);
    }
    for f in d.faces() {
        let rec = f.record();
        let face = topology::Face {
            sides: rec.sides.map(ShellId::index),
            loops: rec
                .loops
                .iter()
                .map(|l| {
                    l.uses
                        .iter()
                        .map(|u| topology::Use {
                            edge: u.edge.index(),
                            forward: u.sense == Sense::Forward,
                        })
                        .collect()
                })
                .collect(),
        };
        put(&mut b.faces, f.id().index(), face);
    }
    for e in d.edges() {
        let g = e.geometry();
        let edge = topology::Edge {
            ends: g.ends.map(VertexId::index),
            collapsed: g.shape == EdgeShape::Collapsed,
            fins: e
                .adjacency()
                .fins
                .iter()
                .map(|f| (f.face.index(), f.sense == Sense::Forward))
                .collect(),
        };
        put(&mut b.edges, e.id().index(), edge);
    }
    for v in d.vertices() {
        let i = v.id().index();
        if b.vertices.len() <= i {
            b.vertices.resize(i + 1, false);
        }
        b.vertices[i] = true;
    }
    b
}

/// The oracle's violations a structure cause stands for.
fn stands_for(cause: &StructureCause, v: &Violation) -> bool {
    let want = match cause {
        StructureCause::Outside => "Outside",
        StructureCause::Dangling { .. } => "Dangling",
        StructureCause::FinWithoutUse { .. }
        | StructureCause::UseWithoutFin { .. }
        | StructureCause::RepeatedFin { .. } => "Radial",
        StructureCause::WireWithFins { .. } => "WireWithFins",
        StructureCause::FaceWithoutLoop { .. } => "FaceWithoutLoop",
        StructureCause::EmptyLoop { .. } => "EmptyLoop",
        StructureCause::LoopNotConnected { .. } => "LoopNotConnected",
        StructureCause::RepeatedUse { .. } => "RepeatedUse",
        StructureCause::VertexOnTwoLoops { .. } => "VertexOnTwoLoops",
        StructureCause::CollapsedEnds { .. } => "CollapsedEnds",
        StructureCause::LooseEdge { .. } => "LooseEdge",
        StructureCause::SidesDisagree { .. } => "SidesDisagree",
        StructureCause::LooseVertex { .. } => "LooseVertex",
        StructureCause::EmptyShell { .. } => "EmptyShell",
        StructureCause::ShellNotConnected { .. } => "ShellNotConnected",
        StructureCause::RegionWithoutShell { .. } => "RegionWithoutShell",
        // A use's geometry of the wrong kind or interval: geometry the oracle does not see.
        _ => return false,
    };
    format!("{v:?}").split([' ', '{']).next() == Some(want)
}

/// Finishes `d`, holding the structure check to the oracle, and gives the cause.
fn outcome(d: Draft) -> Result<(), FinishCause> {
    let found = topology::violations(&incidence(&d));
    let result = d
        .finish(&Document::default())
        .map(|_| ())
        .map_err(|u| u.cause);
    match &result {
        Err(FinishCause::Structure(
            c @ (StructureCause::PointUseOfCurve { .. }
            | StructureCause::PcurveInterval { .. }
            | StructureCause::EdgeOutsideDomain { .. }),
        )) => assert!(found.is_empty(), "{c}: oracle found {found:?}"),
        Err(FinishCause::Structure(c)) => assert!(
            found.iter().any(|v| stands_for(c, v)),
            "refused for {c}, oracle found {found:?}"
        ),
        _ => assert!(
            found.is_empty(),
            "finish gave {result:?}, oracle found {found:?}"
        ),
    }
    result
}

fn refused(d: Draft) -> &'static str {
    outcome(d).unwrap_err().name()
}

#[test]
fn valid_bodies_finish() {
    for (name, d) in [
        ("block", block().0),
        ("cylinder", cylinder(1.0).d),
        ("sphere", sphere().0.d),
        ("cone", cone()),
    ] {
        let b = incidence(&d);
        for shell in 0..2 {
            assert_eq!(topology::genus(&b, shell), Some(0), "{name}");
        }
        assert_eq!(outcome(d), Ok(()), "{name}");
    }
}

#[test]
fn each_broken_structure_is_refused_with_its_cause() {
    type Edit = fn(&mut Draft, &[FaceId]);
    let cases: [(&str, Edit); 15] = [
        ("outside_region", |d, _| {
            d.region_mut(RegionId::OUTSIDE).unwrap().solid = true;
        }),
        ("dangling_reference", |d, _| {
            let v = d.vertices().next().unwrap().id();
            d.remove_vertex(v);
        }),
        ("fin_without_use", |d, f| {
            let e = d.face(f[1]).unwrap().record().loops[0].uses[0].edge;
            d.adjacency_mut(e)
                .unwrap()
                .fins
                .push(Fin::new(f[5], Sense::Forward));
        }),
        ("wire_with_fins", |d, _| {
            let e = d.edges().next().unwrap().id();
            let s = d.shells().next().unwrap().id();
            d.shell_mut(s).unwrap().wires.push(e);
        }),
        ("face_without_loop", |d, f| {
            d.face_mut(f[0]).unwrap().loops.clear();
            let edges: Vec<EdgeId> = d.edges().map(scx_brep::Edge::id).collect();
            for e in edges {
                d.adjacency_mut(e)
                    .unwrap()
                    .fins
                    .retain(|fin| fin.face != f[0]);
            }
        }),
        ("empty_loop", |d, f| {
            d.face_mut(f[0])
                .unwrap()
                .loops
                .push(LoopRecord::new(vec![]));
        }),
        ("loop_not_connected", |d, f| {
            d.face_mut(f[0]).unwrap().loops[0].uses.swap(0, 1);
        }),
        ("point_use_of_curve", |d, f| {
            d.face_mut(f[0]).unwrap().loops[0].uses[0].geom = UseGeom::Point(Point2::new(0.0, 0.0));
        }),
        ("pcurve_interval", |d, f| {
            if let UseGeom::Pcurve { interval, .. } =
                &mut d.face_mut(f[0]).unwrap().loops[0].uses[0].geom
            {
                *interval = ext(0.0, 0.5);
            }
        }),
        ("use_without_fin", |d, f| {
            let e = d.face(f[0]).unwrap().record().loops[0].uses[0].edge;
            d.adjacency_mut(e).unwrap().fins.clear();
        }),
        ("repeated_fin", |d, f| {
            let e = d.face(f[0]).unwrap().record().loops[0].uses[0].edge;
            let fins = &mut d.adjacency_mut(e).unwrap().fins;
            fins.push(fins[0]);
        }),
        ("collapsed_edge_ends", |d, _| {
            let e = d.edges().next().unwrap().id();
            d.edge_mut(e).unwrap().shape = EdgeShape::Collapsed;
        }),
        ("loose_edge", |d, _| {
            let [a, b] = d.edges().next().unwrap().geometry().ends;
            let c = line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
            curve_edge(d, &c, ext(0.0, 1.0), [a, b]);
        }),
        ("sides_disagree", |d, f| {
            d.face_mut(f[2]).unwrap().sides.swap(0, 1);
        }),
        ("loose_vertex", |d, _| {
            vertex(d, 5.0, 5.0, 5.0);
        }),
    ];
    for (name, edit) in cases {
        let (mut d, faces) = block();
        edit(&mut d, &faces);
        assert_eq!(refused(d), name);
    }

    let (mut d, _) = block();
    d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    assert_eq!(refused(d), "empty_shell");

    let (mut d, _) = block();
    d.add_region(true).unwrap();
    assert_eq!(refused(d), "region_without_shell");

    // Two blocks between one pair of shells: each shell is two pieces.
    let mut d = Draft::new();
    let shells = solid_shells(&mut d);
    add_block(&mut d, shells, 0.0);
    add_block(&mut d, shells, 3.0);
    let cause = outcome(d).unwrap_err();
    assert_eq!(
        cause,
        FinishCause::Structure(StructureCause::ShellNotConnected { shell: shells[0] })
    );

    // A second loop repeating the cap's circle.
    let mut c = cylinder(1.0);
    let lp = c.d.face(c.bottom_cap).unwrap().record().loops[0].clone();
    c.d.face_mut(c.bottom_cap).unwrap().loops.push(lp);
    assert_eq!(refused(c.d), "repeated_use");

    // A second loop on the cap at a vertex the first loop has: a point use of a collapsed
    // edge there.
    let mut c = cylinder(1.0);
    let e = collapsed_edge(&mut c.d, c.bottom);
    let lp = LoopRecord::new(vec![EdgeUse::new(
        e,
        Sense::Forward,
        UseGeom::Point(Point2::new(1.0, 0.0)),
    )]);
    c.d.face_mut(c.bottom_cap).unwrap().loops.push(lp);
    c.d.adjacency_mut(e)
        .unwrap()
        .fins
        .push(Fin::new(c.bottom_cap, Sense::Forward));
    assert_eq!(refused(c.d), "vertex_on_two_loops");
}

#[test]
fn each_broken_geometry_is_refused_with_its_cause() {
    // A corner moved off its edges' ends.
    let (mut d, _) = block();
    let v = d.vertices().next().unwrap().id();
    d.vertex_mut(v).unwrap().point = Point3::new(1e-3, 0.0, 0.0);
    assert_eq!(refused(d), "edge_end_off_vertex");

    // A wire shorter than its accuracy.
    let mut d = Draft::new();
    let s = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let a = vertex(&mut d, 0.0, 0.0, 0.0);
    let b = vertex(&mut d, 1e-6, 0.0, 0.0);
    let c = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
    let e = curve_edge(&mut d, &c, ext(0.0, 1e-6), [a, b]);
    d.shell_mut(s).unwrap().wires.push(e);
    assert_eq!(refused(d), "edge_too_short");

    // The seam's far copy a millimetre's thousandth along: its ends miss their vertices.
    let mut c = cylinder(1.0);
    c.d.face_mut(c.side).unwrap().loops[0].uses[1].geom =
        uv_line(TAU + 1e-3, 0.0, 0.0, 2.0, ext(0.0, 1.0));
    assert_eq!(refused(c.d), "use_end_off_vertex");

    // The bottom circle's pcurve at twice its speed: right ends, wrong middle.
    let mut c = cylinder(1.0);
    c.d.face_mut(c.side).unwrap().loops[0].uses[0].geom =
        uv_line(0.0, 0.0, 2.0, 0.0, ext(0.0, TAU));
    assert_eq!(refused(c.d), "pcurve_off_edge");

    // At nine times its speed every regular sample lifts onto the circle, a turn and more
    // apart; the check halves those steps (PF1132), and the first new sample, a sixteenth of
    // a turn round the circle, lifts half a turn from it.
    let mut c = cylinder(1.0);
    c.d.face_mut(c.side).unwrap().loops[0].uses[0].geom =
        uv_line(0.0, 0.0, 9.0, 0.0, ext(0.0, TAU));
    assert_eq!(refused(c.d), "pcurve_off_edge");

    // A side going twice round: closed and turning the right way, but covering the
    // cylinder twice.
    assert_eq!(refused(cylinder(2.0).d), "face_wraps");

    // The north pole's use as a point past the pole.
    let (mut ball, face) = sphere();
    ball.d.face_mut(face).unwrap().loops[0].uses[2].geom = UseGeom::Point(Point2::new(0.5, 1.5));
    assert_eq!(refused(ball.d), "outside_domain");

    // Both of the seam's uses at u = 0: the loop does not close across the seam.
    let (mut ball, face) = sphere();
    let (_, _, g) = meridian();
    ball.d.face_mut(face).unwrap().loops[0].uses[1].geom = g;
    assert_eq!(refused(ball.d), "loop_open_in_uv");

    // No pole edges: up the seam and straight back down, the poles' lines not in the loop.
    let mut ball = sphere_parts();
    for e in [ball.south, ball.north] {
        ball.d.remove_edge(e);
    }
    let (_, _, g) = meridian();
    let lp = vec![
        EdgeUse::new(ball.seam, Sense::Forward, shifted(&g, 1.0)),
        EdgeUse::new(ball.seam, Sense::Reversed, g),
    ];
    ball.d
        .add_face(FaceRecord::new(
            sphere_surface(),
            ball.shells,
            vec![LoopRecord::new(lp)],
        ))
        .unwrap();
    assert_eq!(refused(ball.d), "loop_open_in_uv");

    // The sphere turned inside out in its records only: sides swapped and the loop run
    // backwards, the surface's normal still outward, so the loop turns clockwise from the
    // front.
    let mut ball = sphere_parts();
    let (_, _, g) = meridian();
    let lp: Vec<EdgeUse> = ball_loop(&ball, &g)
        .into_iter()
        .rev()
        .map(|u| EdgeUse::new(u.edge, u.sense.reversed(), u.geom))
        .collect();
    let [outer, inner] = ball.shells;
    ball.d
        .add_face(FaceRecord::new(
            sphere_surface(),
            [inner, outer],
            vec![LoopRecord::new(lp)],
        ))
        .unwrap();
    assert_eq!(refused(ball.d), "loop_orientation");
}

/// A wire edge on a degree-1 NURBS curve over [0, 1] with `interval` as its interval.
fn nurbs_wire(interval: Extent1d) -> Draft {
    let mut d = Draft::new();
    let s = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let a = vertex(&mut d, 0.0, 0.0, 0.0);
    let b = vertex(&mut d, 1.0, 0.0, 0.0);
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsCurve::new(knots, vec![[0.0; 3], [1.0, 0.0, 0.0]], None).unwrap();
    let e = curve_edge(&mut d, &Curve::Nurbs(Arc::new(n)), interval, [a, b]);
    d.shell_mut(s).unwrap().wires.push(e);
    d
}

/// PF1769: an edge's interval past its NURBS curve's knot range, even by a rounding, is
/// refused at `finish` naming the edge, where `Curve::nurbs_form` would refuse it later; an
/// interval ending at the knot range's end is kept, and a line or conic has no end to pass.
#[test]
fn an_interval_past_a_nurbs_domain_is_refused_naming_the_edge() {
    assert!(outcome(nurbs_wire(ext(0.0, 1.0))).is_ok());
    for past in [
        ext(0.0, 1.0 + 2e-14),
        ext(0.0, 1.0_f64.next_up()),
        ext(-2e-14, 1.0),
    ] {
        let cause = outcome(nurbs_wire(past)).unwrap_err();
        let FinishCause::Structure(StructureCause::EdgeOutsideDomain { edge }) = cause else {
            panic!("{past:?}: {cause:?}");
        };
        assert_eq!(edge.index(), 0);
        assert_eq!(cause.name(), "edge_outside_domain");
    }
    // A line and a circle have no end: the interval is the edge's alone.
    let mut d = Draft::new();
    let s = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let a = vertex(&mut d, 0.0, 0.0, 0.0);
    let b = vertex(&mut d, 5.0, 0.0, 0.0);
    let c = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap());
    let e = curve_edge(&mut d, &c, ext(0.0, 5.0), [a, b]);
    d.shell_mut(s).unwrap().wires.push(e);
    assert!(outcome(d).is_ok());
}

#[test]
fn the_cause_is_the_lowest_and_the_same_every_run() {
    // Structure before geometry: a loose vertex outranks a moved corner.
    let (mut d, _) = block();
    let v = d.vertices().next().unwrap().id();
    d.vertex_mut(v).unwrap().point = Point3::new(1e-3, 0.0, 0.0);
    vertex(&mut d, 5.0, 5.0, 5.0);
    assert_eq!(refused(d), "loose_vertex");

    // Two loose vertices: the lower is named, on every run.
    let (mut d, _) = block();
    let low = vertex(&mut d, 5.0, 5.0, 5.0);
    vertex(&mut d, 6.0, 6.0, 6.0);
    let first = d.finish(&Document::default()).unwrap_err();
    let want = FinishCause::Structure(StructureCause::LooseVertex { vertex: low });
    assert_eq!(first.cause, want);
    let again = first.draft.finish(&Document::default()).unwrap_err();
    assert_eq!(again.cause, want);

    // Two faces with bad pcurves: the lower face is named.
    let (mut d, faces) = block();
    for f in [faces[4], faces[1]] {
        if let UseGeom::Pcurve { curve, interval } =
            &mut d.face_mut(f).unwrap().loops[0].uses[0].geom
        {
            let start = curve.point(interval.min());
            *curve = Curve2::Line(Line2::new(start, Vec2::new(0.5, 0.5)).unwrap());
        }
    }
    let Err(FinishCause::Geometry(GeometryCause::UseEndOffVertex { face, .. })) = outcome(d) else {
        panic!("not a use's end off its vertex");
    };
    assert_eq!(face, faces[1]);
}

/// The block with an inner loop on its top face (`z = 1`, `u = x`, `v = y`): a slit from
/// `(0.3, 0.5)` to `(0.7, 0.5)`, one line edge used out then back (`out_first`) or back then
/// out, or a T of three slits from `(0.5, 0.5)`.
fn block_with_inner(inner: Inner) -> Draft {
    let (mut d, faces) = block();
    let top = faces[5];
    let surface = d.face_mut(top).unwrap().surface.clone();
    let unit = ext(0.0, 1.0);
    let at = |x: f64, y: f64| Point3::new(x, y, 1.0);
    let uses = match inner {
        Inner::Slit { out_first } => {
            let (p, q) = (at(0.3, 0.5), at(0.7, 0.5));
            let [vp, vq] = [p, q].map(|x| d.add_vertex(VertexRecord::new(x)).unwrap());
            let c = line(p, q);
            let e = curve_edge(&mut d, &c, unit, [vp, vq]);
            let g = pcurve(&c, unit, &surface);
            let mut uses = vec![
                EdgeUse::new(e, Sense::Forward, g.clone()),
                EdgeUse::new(e, Sense::Reversed, g),
            ];
            if !out_first {
                uses.reverse();
            }
            uses
        }
        Inner::Tee => {
            // Three slits from the middle of the face, each out and back.
            let c = at(0.5, 0.5);
            let vc = d.add_vertex(VertexRecord::new(c)).unwrap();
            let mut uses = Vec::new();
            for tip in [at(0.7, 0.5), at(0.5, 0.7), at(0.3, 0.5)] {
                let vt = d.add_vertex(VertexRecord::new(tip)).unwrap();
                let l = line(c, tip);
                let e = curve_edge(&mut d, &l, unit, [vc, vt]);
                let g = pcurve(&l, unit, &surface);
                uses.push(EdgeUse::new(e, Sense::Forward, g.clone()));
                uses.push(EdgeUse::new(e, Sense::Reversed, g));
            }
            uses
        }
    };
    // A loop edit leaves the fins to the caller.
    for u in &uses {
        d.adjacency_mut(u.edge)
            .unwrap()
            .fins
            .push(Fin::new(top, u.sense));
    }
    d.face_mut(top).unwrap().loops.push(LoopRecord::new(uses));
    d
}

#[derive(Clone, Copy)]
enum Inner {
    Slit { out_first: bool },
    Tee,
}

/// A slit inner loop (81 §38, §39) is its own reverse: read backwards it is the same two
/// uses, so it has no way to turn and either order finishes; so does a tree of slits. (A
/// loop that does turn the wrong way is still refused: the inside-out sphere above.)
#[test]
fn a_slit_inner_loop_has_no_way_to_turn_and_finishes() {
    for out_first in [true, false] {
        assert_eq!(
            outcome(block_with_inner(Inner::Slit { out_first })),
            Ok(()),
            "{out_first}"
        );
    }
    assert_eq!(outcome(block_with_inner(Inner::Tee)), Ok(()));
}

/// `Use::offered`: the finish's checks of one use, asked of a pcurve offered in its place,
/// give the cause the finish gives once that pcurve is installed. The sphere's seam use at
/// `u = 0` (its bound `0.2`), offered a pcurve that reaches the north pole `0.1` before its
/// end and then runs `0.45` along the pole's line (a dog-leg, the pin's Edgeuse 20); and
/// offered its own pcurve, which passes.
#[test]
fn a_pcurve_offered_for_one_use_is_refused_as_the_finish_refuses_it() {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    let bound = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(0.2)).unwrap(),
        basis: Basis::Measured,
    });
    let (mut ball, face) = sphere();
    ball.d.face_mut(face).unwrap().loops[0].uses[3].bound = Some(bound);
    let (_, over, own) = meridian();
    let UseGeom::Pcurve { curve: own, .. } = own else {
        panic!("not a pcurve")
    };
    let a = FRAC_PI_2 - 0.1;
    let knots = KnotVector::new(1, vec![-FRAC_PI_2, -FRAC_PI_2, a, FRAC_PI_2, FRAC_PI_2]).unwrap();
    let leg = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(knots, vec![[0.0, 0.0], [0.0, 1.0], [0.45, 1.0]], None).unwrap(),
    ));
    let res = Document::default().resolution();
    let offered = |d: &Draft, c: &Curve2| {
        let f = d.face(face).unwrap();
        let u = f.loops().next().unwrap().uses().nth(3).unwrap();
        assert_eq!((u.record().edge, u.sense()), (ball.seam, Sense::Reversed));
        u.offered(c, over, res).unwrap()
    };
    assert_eq!(offered(&ball.d, &own), Ok(()));
    let got = offered(&ball.d, &leg);
    assert!(matches!(got, Err(GeometryCause::DogLeg { .. })), "{got:?}");

    ball.d.face_mut(face).unwrap().loops[0].uses[3].geom = UseGeom::Pcurve {
        curve: leg,
        interval: over,
    };
    assert_eq!(outcome(ball.d), got.map_err(FinishCause::Geometry));
}

/// A cylinder wall sheet of radius 1.5 and height 2 between two straight seams `lap` apart
/// round the circle, its bottom and top circles each running a turn and `lap` (in mm on the
/// wall) from one seam to the other: the wall covers the stretch between the seams twice,
/// and every joint is exact. Its foot vertex (the bottom of the first seam) records `foot`.
fn lapping_wall(lap: f64, foot: Option<f64>) -> Draft {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::fmath;
    use scx_num::units::Accuracy;
    let r = 1.5;
    let du = lap / r;
    let mut d = Draft::new();
    let s = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let at = |a: f64, z: f64| Point3::new(r * fmath::cos(a), r * fmath::sin(a), z);
    let [a0, a1, c0, c1] = [at(0.0, 0.0), at(du, 0.0), at(0.0, 2.0), at(du, 2.0)]
        .map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    d.vertex_mut(a0).unwrap().accuracy = foot.map(|mm| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Stated,
        })
    });
    let circle = |z: f64| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    };
    let round = ext(0.0, TAU + du);
    let (c_low, c_high) = (circle(0.0), circle(2.0));
    let bottom = curve_edge(&mut d, &c_low, round, [a0, a1]);
    let top = curve_edge(&mut d, &c_high, round, [c0, c1]);
    let first = curve_edge(
        &mut d,
        &line(at(0.0, 0.0), at(0.0, 2.0)),
        ext(0.0, 1.0),
        [a0, c0],
    );
    let second = curve_edge(
        &mut d,
        &line(at(du, 0.0), at(du, 2.0)),
        ext(0.0, 1.0),
        [a1, c1],
    );
    let surface =
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
    let low = pcurve(&c_low, round, &surface);
    // Where the bottom circle ends in uv, a period and the lap's `u` past its start.
    let UseGeom::Pcurve { curve, .. } = &low else {
        panic!("not a pcurve");
    };
    let past = curve.point(TAU + du).x;
    let wall = vec![
        EdgeUse::new(bottom, Sense::Forward, low.clone()),
        EdgeUse::new(
            second,
            Sense::Forward,
            uv_line(past, 0.0, 0.0, 2.0, ext(0.0, 1.0)),
        ),
        EdgeUse::new(top, Sense::Reversed, pcurve(&c_high, round, &surface)),
        EdgeUse::new(
            first,
            Sense::Reversed,
            uv_line(0.0, 0.0, 0.0, 2.0, ext(0.0, 1.0)),
        ),
    ];
    d.add_face(FaceRecord::new(
        surface,
        [s, s],
        vec![LoopRecord::new(wall)],
    ))
    .unwrap();
    d
}

/// A review's counterexample to widening the `face_wraps` zone by any joint's budget
/// (PF2707): a wall lapping 4.5e-3 mm past its seam, every joint exact, wraps; a 5e-3 budget
/// recorded at its foot vertex is what a joint there may stand apart, not how far the wall
/// may cover itself twice, so it wraps with that budget too. A lap within the zone is one
/// place.
#[test]
fn a_wall_lapping_past_its_seam_wraps_whatever_its_foot_vertex_allows() {
    let zone = Resolution::default().zone().mm();
    for foot in [None, Some(5e-3)] {
        assert_eq!(
            refused(lapping_wall(4.5e-3, foot)),
            "face_wraps",
            "{foot:?}"
        );
        assert_eq!(outcome(lapping_wall(0.5 * zone, foot)), Ok(()), "{foot:?}");
    }
}

/// The lapping wall (its foot lapping `lap` past the seam, the joints there exact), its
/// second seam slanting to `lap * top_k` at the top, the top circle running one turn from
/// that angle, so that its far end stands at the first seam's top vertex only within that
/// vertex's accuracy `top` (a joint gap at the top row).
fn slanted_lapping_wall(lap: f64, top_k: f64, top: Option<f64>) -> Draft {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::fmath;
    use scx_num::units::Accuracy;
    let r = 1.5;
    let du = lap / r;
    let du2 = du * top_k;
    let mut d = Draft::new();
    let s = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let at = |a: f64, z: f64| Point3::new(r * fmath::cos(a), r * fmath::sin(a), z);
    let [a0, a1, c0, c1] = [at(0.0, 0.0), at(du, 0.0), at(0.0, 2.0), at(du2, 2.0)]
        .map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    d.vertex_mut(c0).unwrap().accuracy = top.map(|mm| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Stated,
        })
    });
    let circle = |z: f64| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    };
    let (round, round_top) = (ext(0.0, TAU + du), ext(du2, TAU + du2));
    let (c_low, c_high) = (circle(0.0), circle(2.0));
    let bottom = curve_edge(&mut d, &c_low, round, [a0, a1]);
    let top_edge = curve_edge(&mut d, &c_high, round_top, [c0, c1]);
    let first = curve_edge(
        &mut d,
        &line(at(0.0, 0.0), at(0.0, 2.0)),
        ext(0.0, 1.0),
        [a0, c0],
    );
    let second = curve_edge(
        &mut d,
        &line(at(du, 0.0), at(du2, 2.0)),
        ext(0.0, 1.0),
        [a1, c1],
    );
    let surface =
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
    let low = pcurve(&c_low, round, &surface);
    let high = pcurve(&c_high, round_top, &surface);
    let end_u = |g: &UseGeom, t: f64| {
        let UseGeom::Pcurve { curve, .. } = g else {
            panic!("not a pcurve");
        };
        curve.point(t).x
    };
    let (past, past2) = (end_u(&low, TAU + du), end_u(&high, TAU + du2));
    let wall = vec![
        EdgeUse::new(bottom, Sense::Forward, low),
        EdgeUse::new(
            second,
            Sense::Forward,
            uv_line(past, 0.0, past2 - past, 2.0, ext(0.0, 1.0)),
        ),
        EdgeUse::new(top_edge, Sense::Reversed, high),
        EdgeUse::new(
            first,
            Sense::Reversed,
            uv_line(0.0, 0.0, 0.0, 2.0, ext(0.0, 1.0)),
        ),
    ];
    d.add_face(FaceRecord::new(
        surface,
        [s, s],
        vec![LoopRecord::new(wall)],
    ))
    .unwrap();
    d
}

#[test]
fn a_slanted_wall_lapping_past_its_seam_wraps_whatever_its_top_vertex_allows() {
    // scn-review-2 on PF2707 slice 2: a joint's gap at the top row, allowed by the top
    // vertex's accuracy, does not explain the stretch covered twice below it.
    // With no accuracy at the top vertex the gap is not allowed at all.
    assert_eq!(
        refused(slanted_lapping_wall(4.5e-3, 1.001, None)),
        "edge_end_off_vertex"
    );
    for (lap, top_k, top) in [
        (4.5e-3, 1.001, Some(5e-3)),
        (4.5e-3, 1.0, Some(5e-3)),
        (1e-4, 1.01, Some(2e-4)),
    ] {
        assert_eq!(
            refused(slanted_lapping_wall(lap, top_k, top)),
            "face_wraps",
            "{lap:e} {top_k} {top:?}"
        );
    }
}

/// A Duffy triangle's sheet: the net quadratic across (`u`) and linear along (`v`), its side
/// `u = 0` collapsed to the apex and bulged between, the pole a collapsed edge used along
/// that side (as `iso_sheet` writes it, and the stitch since PF2699).
fn duffy_sheet() -> (scx_brep::Brep, FaceId) {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let (apex, b, c) = ([-1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 2.0, 0.0]);
    let mid = |p: [f64; 3]| [-0.5, p[1], 0.3];
    let pts = vec![apex, apex, mid(b), mid(c), b, c];
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap();
    let on = Surface::Nurbs(Arc::new(n.clone()));
    let loops = scx_brep::iso_face::box_loops(&n.domain()).unwrap();
    scx_brep::iso_face::iso_sheet(
        &on,
        &n,
        loops,
        true,
        &mut scx_num::budget::Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
}

/// PF2813: the body the stitch wrote before PF2699, built by hand: a Duffy triangle's pole
/// used as a point, so the loop jumps along the net's collapsed side from where it meets the
/// pole to where it leaves. Its ends lift to one point and the net has no speed along that
/// side, so each direction's own speed passed the joint and `finish` called the body clean;
/// a mesher then took the jump for a side of the face with both ends at the pole's vertex.
/// The side is proved collapsed on the control points, so the jump is now refused as a loop
/// open in uv. The sheet as written, the pole used along the side, still finishes.
#[test]
fn a_pole_used_as_a_point_on_a_nets_collapsed_side_is_open() {
    let (body, face) = duffy_sheet();
    let mut d = body.edit();
    let f = d.face_mut(face).unwrap();
    let mut poles = 0;
    for u in &mut f.loops[0].uses {
        if let UseGeom::Pcurve { curve, interval } = &u.geom {
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            if a.x == 0.0 && b.x == 0.0 {
                poles += 1;
                u.geom = UseGeom::Point(a);
            }
        }
    }
    assert_eq!(poles, 1);
    let err = d.finish(&Document::default()).unwrap_err();
    assert!(
        matches!(
            err.cause,
            FinishCause::Geometry(GeometryCause::LoopOpenInUv { .. })
        ),
        "{:?}",
        err.cause
    );
    let mut d = body.edit();
    d.face_mut(face).unwrap();
    d.finish_checking_all(&Document::default()).unwrap();
}

/// `finish_sides_carried` (PF4800) checks every invariant but the orientation, which the
/// bodies it names carry in: a block whose shells are swapped (inside out), which `finish`
/// refuses by its side, finishes. The result's sides hold for its next edit exactly where
/// every body named had them hold: carried from bodies `finish` checked, an edit that
/// writes nothing finishes on what they proved; carried with one finished unoriented among
/// them, the edit is checked whole and the block is refused as inside out.
#[test]
fn carried_sides_are_not_checked_and_hold_only_where_their_sources_do() {
    let doc = Document::default();
    let inside_out = || {
        let mut d = Draft::new();
        let [outer, inner] = solid_shells(&mut d);
        add_block(&mut d, [inner, outer], 0.0);
        d
    };
    let orientation = |r: Result<
        (scx_brep::Brep, scx_brep::Changes),
        Box<scx_brep::Unfinished>,
    >| {
        matches!(r.map(|_| ()), Err(e) if matches!(e.cause, FinishCause::Orientation(_)))
    };
    assert!(orientation(inside_out().finish(&doc)));
    let (held, _) = block().0.finish(&doc).unwrap();
    let (loose, _) = block().0.finish_unoriented(&doc).unwrap();
    let (carried, _) = inside_out().finish_sides_carried(&doc, &[&held]).unwrap();
    assert!(carried.edit().finish(&doc).is_ok());
    let (unheld, _) = inside_out()
        .finish_sides_carried(&doc, &[&held, &loose])
        .unwrap();
    assert!(orientation(unheld.edit().finish(&doc)));
    // The check `finish_sides_carried` leaves out is still the caller's to ask.
    assert!(orientation(carried.edit().finish_checking_all(&doc)));
}

#[test]
fn a_spherical_wall_keeps_its_orientation_when_the_seam_is_removed() {
    use scx_testkit::bodies::made::cut_sphere;
    let doc = Document::default();
    for offset in [0.25, 2.25, 4.5] {
        let made = cut_sphere(
            &Frame::WORLD,
            Length::from_mm(5.),
            Length::from_mm(offset),
            &doc,
        )
        .unwrap();
        let mut draft = made.body.into_draft();
        let face = draft.face_mut(made.faces.sphere).unwrap();
        let outer = face.loops.remove(0);
        let seam = outer.uses[0].edge;
        for (i, v) in [(1, 0.), (3, 1.)] {
            let mut pole = outer.uses[i].clone();
            pole.geom = UseGeom::Point(Point2::new(0., v));
            face.loops.insert(0, LoopRecord::new(vec![pole]));
        }
        draft.remove_edge(seam).unwrap();
        let body = draft.finish(&doc).map_err(|e| e.cause).unwrap().0;
        let mut reversed = body.into_draft();
        for id in [made.faces.sphere, made.faces.disc] {
            reversed.face_mut(id).unwrap().sides.swap(0, 1);
        }
        assert!(
            matches!(reversed.finish(&doc), Err(e) if matches!(e.cause, FinishCause::Orientation(_)))
        );
    }
}
