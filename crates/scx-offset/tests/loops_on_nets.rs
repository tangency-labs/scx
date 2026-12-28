// Written for solidcorex. Apache-2.0.
//! The loops of a flat wall are read as well on a net as on a plane (row `PF9715`): a side cut back past a boss on
//! the wall beside it, whose foot then crosses the wall's new edge.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeShape, FaceId, UseGeom};
use scx_check::Scope;
use scx_curve::{Curve, Curve2};
use scx_make::{Span, extrude_joined};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc_b11::{block, cut, cylinder, face_at, mm, union, vol};

fn run<T>(proofs: Proofs, promote: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A block 40 x 40 x 20, a boss 10 x 10 x 8 on its wall x = 40 from y 15 to 25, and the side y = 40 moved in by `d`: the
/// block loses `800 d`, and the boss stays whole while the wall still holds a part of it.
#[test]
fn a_side_cut_back_past_a_boss_is_right_or_refused_on_nets() {
    let b = union(
        &block([0.; 3], [40., 40., 20.]),
        &block([40., 15., 8.], [10., 10., 8.]),
    );
    let side = face_at(&b, [20., 40., 10.]);
    let wall = face_at(&b, [40., 35., 10.]);
    let nets: Brep = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for d in [5., 14.99, 15., 15.01, 17., 20., 24.] {
            for (form, b, promote) in [
                ("planes", &b, true),
                ("nets", &nets, true),
                ("nets kept", &nets, false),
            ] {
                let name = format!("{form} by {d}, {proofs:?}");
                let made = run(proofs, promote, |cx| {
                    offset_faces(b, &[(side, mm(-d))], Join::Extend, cx)
                });
                // on nets kept as they are nothing cuts the loops where they cross
                if !promote && d >= 15. {
                    let Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                        faces,
                        cause,
                    })) = made
                    else {
                        panic!("{name}: {:?}", made.map(|m| vol(&m.body)));
                    };
                    assert_eq!(faces, [wall], "{name}");
                    // past the foot's middle the foot lies outside the wall
                    let crossed = Some(TopologyCause::LoopCrossesItself { face: wall });
                    assert_eq!(cause, crossed.filter(|_| d <= 20.), "{name}");
                    continue;
                }
                let made = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).body;
                let want = 32800. - 800. * d;
                let v = vol(&made);
                assert!((v - want).abs() < 1e-8 * want, "{name}: {v} for {want}");
                let found = run(proofs, true, |cx| scx_check::check(&made, cx, Scope::Full));
                assert!(found.unwrap().list.is_empty(), "{name}");
            }
        }
    }
}

/// Whether one face alone uses `e`, twice.
fn joint(e: Edge<'_>) -> bool {
    let mut fins = e.fins().map(|f| f.face);
    fins.len() == 2 && fins.next() == fins.next()
}

/// `body` with a wall whose chart closes at one upright edge, a hole drilled in it: a short stretch of that edge led
/// along the wall to the hole nearer to `near` and across its rim, in space and in one of its two images; and the wall.
fn joint_over_the_rim(body: &Brep, near: Point3) -> (Brep, FaceId) {
    // not the drill's own
    let upright = |e: &Edge<'_>| (e.start().point().z - e.end().point().z).abs() > 9.;
    let edge = body.edges().find(|e| joint(*e) && upright(e)).unwrap();
    let wall = edge.uses().next().unwrap().face();
    let level = |p: Point3| (p.z - 5.).abs() < 1.5;
    let far = |l: &scx_brep::Loop<'_>| {
        l.uses()
            .next()
            .unwrap()
            .edge()
            .start()
            .point()
            .distance(near)
    };
    let rim = wall
        .loops()
        .filter(|l| l.uses().all(|u| level(u.edge().start().point())))
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap();
    let images = |u: scx_brep::Use<'_>| match u.geom() {
        UseGeom::Pcurve { curve, interval } => (curve.clone(), interval.min(), interval.max()),
        UseGeom::Point(_) => panic!("a use without a curve"),
    };
    // where the rim runs most nearly up or down, so that level is across it
    let surface = wall.surface();
    let (rim, lo, hi) = images(rim.uses().next().unwrap());
    let at = |k: f64| rim.point(lo + k * (hi - lo));
    let steep = |k: f64| {
        let way = surface.point(at(k + 1e-3)) - surface.point(at(k - 1e-3));
        way.dot(Vec3::Z).abs() / way.length()
    };
    let k = (1..64).map(|i| f64::from(i) / 64.);
    let on = at(k.max_by(|a, b| steep(*a).total_cmp(&steep(*b))).unwrap());
    let beside = |d: f64| Point2::new(on.x + d, on.y);
    let d = 0.02 * 1e-4 / surface.point(beside(1e-4)).distance(surface.point(on));
    // away from the places where `loops_crossed` reads whether the wall turns at the edge
    let side = edge.uses().next().unwrap();
    let (image, a, z) = images(side);
    let t = [0., 0.52, 0.55, 0.58, 0.61, 1.].map(|k| a + k * (z - a));
    let [t0, t1, t2, t3, t4, t5] = t;
    let through = [
        image.point(t0),
        image.point(t1),
        beside(-d),
        beside(d),
        image.point(t4),
        image.point(t5),
    ];
    let knots = || KnotVector::new(1, vec![t0, t0, t1, t2, t3, t4, t5, t5]).unwrap();
    let drawn = through.map(|p| surface.point(p)).map(|p| [p.x, p.y, p.z]);
    let drawn = NurbsCurve::new(knots(), drawn.to_vec(), None).unwrap();
    let image = NurbsCurve::new(knots(), through.map(|p| [p.x, p.y]).to_vec(), None).unwrap();
    let (edge, sense, wall) = (edge.id(), side.sense(), wall.id());
    let mut d = body.clone().into_draft();
    let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(edge).unwrap().shape else {
        panic!("an edge without a curve");
    };
    *curve = Curve::Nurbs(Arc::new(drawn));
    // the other image stays at the chart's side, and the record says how far off that is
    for l in &mut d.face_mut(wall).unwrap().loops {
        for u in l.uses.iter_mut().filter(|u| u.edge == edge) {
            if let (UseGeom::Pcurve { curve, .. }, true) = (&mut u.geom, u.sense == sense) {
                *curve = Curve2::Nurbs(Arc::new(image.clone()));
            }
            u.bound = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(20.)).unwrap(),
                basis: Basis::Measured,
            }));
        }
    }
    let made = d.finish_unoriented(&Document::default());
    (made.map_err(|u| u.cause).unwrap().0, wall)
}

/// A drop, its wall one closed spline with a sharp edge where it closes; and a round pin, whose wall closes smoothly, as a
/// cylinder and as a net.
#[test]
fn a_sharp_joint_across_a_rim_is_a_crossing_and_a_seam_is_not() {
    let doc = Document::default();
    let p = Point2::new;
    let turn = |start, c1, c2, end| Segment::Cubic { start, c1, c2, end };
    let outline = vec![
        turn(p(0., 0.), p(4., -6.), p(14., -7.), p(14., 0.)),
        turn(p(14., 0.), p(14., 7.), p(4., 6.), p(0., 0.)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.), mm(10.));
    let drop = run(Proofs::Prove, true, |cx| {
        extrude_joined(&region, &[vec![false, true]], &Frame::WORLD, span, cx)
    });
    let drill = cylinder([5., -20., 5.], [0., 1., 0.], 1., 40.);
    let drop = cut(&drop.unwrap().body, &drill);
    let pin = cut(&cylinder([5., 0., 0.], [0., 0., 1.], 5., 10.), &drill);
    let net = scx_bodyq::nurbs_twin(&pin, &[]).unwrap().body;
    let near = Point3::new(5., 4., 5.);
    for (name, body, sharp) in [
        ("drop", drop, true),
        ("pin", pin, false),
        ("net", net, false),
    ] {
        let clear = |b: &Brep, f| {
            let f = b.face(f).unwrap();
            scx_check::loops_crossed(b, f, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let (made, wall) = joint_over_the_rim(&body, near);
        assert_eq!(clear(&body, wall), None, "{name}, as drilled");
        let found = clear(&made, wall);
        assert_eq!(found.is_some(), sharp, "{name}: {found:?}");
        if let Some(two) = found {
            let on = |e| joint(made.edge(e).unwrap());
            assert!(two.into_iter().any(on), "{name}: {two:?}");
        }
    }
}

/// Two windows in a round wall, the upper one's lower edge `by` over the lower one's upper edge: two arcs of one
/// length in two planes. Nearer than an edge's own accuracy they lie along each other, though the
/// planes part them (#913); clear of it they do not.
#[test]
fn arcs_a_hair_apart_in_two_planes_lie_along_each_other() {
    let pin = cylinder([0., 0., -5.], [0., 0., 1.], 1., 10.);
    // off the seam, which runs up the wall at +x
    let low = cut(&pin, &block([0.5, 0.5, -1.], [1., 1., 1.]));
    let both = cut(&low, &block([0.5, 0.5, 0.5], [1., 1., 1.]));
    let wall = both
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    assert_eq!(wall.loops().count(), 3);
    let upper = |z: f64| z > 0.4 && z < 1.6;
    // the upper window, moved down whole
    let near = |by: f64| {
        let mut d = both.clone().into_draft();
        let down = Vec3::new(0., 0., by - 0.5);
        let shift = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, Point3::ORIGIN + down);
        for v in both.vertices().filter(|v| upper(v.point().z)) {
            d.vertex_mut(v.id()).unwrap().point = v.point() + down;
        }
        for e in both.edges() {
            if [e.start(), e.end()].iter().all(|v| upper(v.point().z))
                && let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(e.id()).unwrap().shape
            {
                *curve = curve.transformed(&shift).unwrap().0;
            }
        }
        for f in both.faces() {
            if f.uses().all(|u| upper(u.edge().start().point().z)) {
                d.face_mut(f.id()).unwrap().surface = f.surface().transformed(&shift).unwrap().0;
            }
        }
        let runs: Vec<Vec<_>> = wall
            .loops()
            .map(|l| l.uses().map(|u| (u.edge().id(), u.sense())).collect())
            .collect();
        let doc = Document::default();
        let images = d.exact_loops(wall.surface(), &runs, &doc).unwrap();
        let loops = &mut d.face_mut(wall.id()).unwrap().loops;
        for (l, image) in loops.iter_mut().zip(images) {
            *l = image;
        }
        d.finish_unoriented(&doc).map_err(|u| u.cause).unwrap().0
    };
    let told = |by: f64| {
        let b = near(by);
        let f = b.face(wall.id()).unwrap();
        scx_check::loops_crossed(&b, f, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    assert!(told(5e-6).is_some());
    assert!(told(-5e-6).is_some());
    assert_eq!(told(1e-3), None);
    assert_eq!(told(0.5), None);
}
