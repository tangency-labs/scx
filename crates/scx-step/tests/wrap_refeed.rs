// Written for solidcorex. Apache-2.0.
//! Row PF7347 (SolidCraft's `a_small_wrap_far_from_the_origin_builds_as_at_the_origin`): a
//! 0.2 x 0.3 rectangle wrapped 0.1 high or deep on a rod of radius 10 and height 20.
//! SolidCraft makes the wrapped faces itself and finishes the body face by face
//! ([`Assembler`]), with no pcurves given; far from the origin its edges' ends round, and
//! the uses carry a bound. The rod's volume changes by the closed form
//! `0.06 |rr^2 - 100| / 20` wherever it stands.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceSide};
use scx_check::Scope;
use scx_curve::{Circle, Curve, Line};
use scx_make::cylinder;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::assemble::{Assembler, BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
use scx_step::{ShellRole, SolidOrSheet, Uncertainty};
use scx_surface::{Cylinder, Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The rod on `o` along z, its seam where SolidCraft's is.
fn rod(o: Point3, cx: &mut Cx<'_>) -> Brep {
    let x = Vec3::new(0.817_868_193_157_977_4, 0.575_405_612_260_173_8, 0.0);
    let frame = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    cylinder(&frame, mm(10.0), mm(20.0), cx).unwrap().body
}

/// `rod` with the rectangle, arcs -0.1 to 0.1 mm round from +y and 7 to 7.3 up, wrapped to the
/// radius `rr`.
fn wrapped(rod: &Brep, o: Point3, rr: f64, cx: &mut Cx<'_>) -> Brep {
    let shell = ShellSpec {
        entity: 0,
        role: ShellRole::Outer,
        reversed: false,
    };
    let zone = Uncertainty::Stated(rod.resolution().zone().mm());
    let mut asm = Assembler::new(
        cx.doc,
        SolidOrSheet::Solid,
        zone,
        scx_step::ProvedTo::Document,
        vec![shell],
        None,
    );
    let mut budget = cx.budget();
    let mut next = 0_u64;
    let mut entity = || {
        next += 1;
        next
    };
    let mut corners = Vec::new();
    for v in rod.vertices() {
        corners.push(asm.add_vertex(entity(), v.point()).unwrap());
    }
    // the sketch's way round the wall: x across is -x of the world
    let at = |s: f64, h: f64, r: f64| {
        let t = s / 10.0;
        o + Vec3::new(-sin(t), cos(t), 0.0) * r + Vec3::new(0.0, 0.0, h)
    };
    let sketch = [(-0.1, 7.0), (0.1, 7.0), (0.1, 7.3), (-0.1, 7.3)];
    let points: Vec<Point3> = [10.0, rr]
        .iter()
        .flat_map(|&r| sketch.map(|(s, h)| at(s, h, r)))
        .collect();
    for &p in &points {
        corners.push(asm.add_vertex(entity(), p).unwrap());
    }
    let mut edges: Vec<(EdgeId, Sense)> = Vec::new();
    let mut add = |curve: Curve, a: usize, b: usize, asm: &mut Assembler<'_>| {
        let id = entity();
        let spec = EdgeSpec {
            entity: id,
            curve_entity: id,
            curve,
            start: corners[a],
            end: corners[b],
            same_sense: true,
        };
        edges.push(asm.add_edge(spec, &mut budget, cx.stop).unwrap());
        edges.len() - 1
    };
    let of = |v: scx_brep::VertexId| rod.vertices().position(|w| w.id() == v).unwrap();
    for e in rod.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("a rod's edge");
        };
        let [s, t] = e.ends();
        add(curve.clone(), of(s), of(t), &mut asm);
    }
    let first = rod.vertices().count();
    let line = |a: usize, b: usize| Curve::Line(Line::through(points[a], points[b]).unwrap());
    let arc = |h: f64, r: f64| {
        let f = Frame::new(
            o + Vec3::new(0.0, 0.0, h),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        Curve::Circle(Circle::new(f.unwrap(), mm(r), Sense::Forward).unwrap())
    };
    let radial: Vec<usize> = (0..4)
        .map(|i| add(line(i, i + 4), first + i, first + i + 4, &mut asm))
        .collect();
    // the rectangle at each radius: its lower arc, its side up, its upper arc (run from the left
    // too, so against the loop), its side down
    let ring: Vec<[(usize, bool); 4]> = [(0, 10.0), (4, rr)]
        .iter()
        .map(|&(k, r)| {
            let v = first + k;
            [
                (add(arc(7.0, r), v, v + 1, &mut asm), true),
                (add(line(k + 1, k + 2), v + 1, v + 2, &mut asm), true),
                (add(arc(7.3, r), v + 3, v + 2, &mut asm), false),
                (add(line(k + 3, k), v + 3, v, &mut asm), true),
            ]
        })
        .collect();
    let run = |(i, forward): (usize, bool)| {
        let (id, sense) = edges[i];
        (id, if forward { sense } else { sense.reversed() })
    };
    let bound = |uses: Vec<(EdgeId, Sense)>, outer: bool| BoundSpec {
        uses,
        outer,
        pcurves: Vec::new(),
    };
    let mut face = |surface: Surface, natural: bool, bounds: Vec<BoundSpec>| {
        asm.add_face(FaceSpec {
            entity: entity(),
            shell: 0,
            surface,
            natural,
            bounds,
            points: Vec::new(),
        });
    };
    let hole = || {
        let back = ring[0].iter().rev().map(|&(e, f)| run((e, !f))).collect();
        bound(back, false)
    };
    for f in rod.faces() {
        let natural = !f.shell(FaceSide::Front).region().is_solid();
        let mut bounds = Vec::new();
        for (k, l) in f.loops().enumerate() {
            let mut uses: Vec<(usize, bool)> = l
                .uses()
                .map(|u| {
                    let id = u.edge().id();
                    let i = rod.edges().position(|e| e.id() == id).unwrap();
                    (i, u.sense() == Sense::Forward)
                })
                .collect();
            if !natural {
                uses = uses.iter().rev().map(|&(e, s)| (e, !s)).collect();
            }
            bounds.push(bound(uses.into_iter().map(&run).collect(), k == 0));
        }
        if matches!(f.surface(), Surface::Cylinder(_)) {
            bounds.push(hole());
        }
        face(f.surface().clone(), natural, bounds);
    }
    for i in 0..4 {
        let j = (i + 1) % 4;
        let (low, high) = (ring[0][i], ring[1][i]);
        // out of the material, raised or sunk: along the loop's turning
        let along = points[j] - points[i];
        let normal = along.cross(points[i + 4] - points[i]);
        let frame = Frame::new(points[i], normal, along).unwrap();
        let uses = vec![
            run(low),
            run((radial[j], true)),
            run((high.0, !high.1)),
            run((radial[i], false)),
        ];
        let plane = Surface::Plane(Plane::new(frame));
        face(plane, true, vec![bound(uses, true)]);
    }
    let y = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let cap = Surface::Cylinder(Cylinder::new(y, mm(rr), Sense::Forward).unwrap());
    let uses = ring[1].iter().map(|&e| run(e)).collect();
    face(cap, true, vec![bound(uses, true)]);
    asm.finish(cx).unwrap_or_else(|e| panic!("finish: {e}")).0
}

/// The change of volume is the closed form to a millionth of it, SolidCraft's own bound, at every
/// place, and the body is clean.
#[test]
fn a_small_wrap_made_face_by_face_changes_the_rod_by_the_closed_form() {
    let doc = Document::default();
    let mut worst = 0.0_f64;
    for depth in [0.1, -0.1] {
        let want = 0.06 * ((10.0 + depth) * (10.0 + depth) - 100.0) / 20.0;
        for d in [0.0, 1e5, 1e6, 1e7] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let o = Point3::new(d, d, d);
            let plain = rod(o, cx);
            let body = wrapped(&plain, o, 10.0 + depth, cx);
            let found = scx_check::check(&body, cx, Scope::Import).unwrap();
            assert!(found.is_clean(), "{d:e}, depth {depth}: {found:?}");
            let off = vol(&body) - vol(&plain) - want;
            println!("{d:e}, depth {depth}: off {off:.4e}");
            worst = worst.max(off.abs() / want.abs());
        }
    }
    assert!(worst < 1e-6, "{worst:e}");
}
