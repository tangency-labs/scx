// Written for solidcorex. Apache-2.0.
//! Which side of a closed shell is outside, for a solid far from the origin with a lip thinner
//! than a billionth of its distance: the wall under the lip is a plane with the lip's metal in
//! front of it and the rest of the solid behind, and so no plane the solid lies to one side of.
//! And for a bar so thin that its volume is next to nothing beside its length cubed.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeShape, FaceId, FaceRecord, FinishCause, RegionId, ShellId,
    ShellRecord, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::bowed_prism;

const SIZES: [f64; 7] = [1e-5, 5e-5, 5e-4, 9.9e-4, 1e-3, 1.01e-3, 0.2];

/// How the spline walls are written: the same places each time.
#[derive(Clone, Copy, Debug)]
enum Walls {
    /// 2 by 5 points.
    Plain,
    /// The same with every weight 2.
    Weighted,
    /// 17 by 5 points, enough to be read all together.
    Dense,
}

fn wall(net: &NurbsSurface<3>, walls: Walls) -> NurbsSurface<3> {
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|a| net.knot_vector(a).clone());
    let points = net.points();
    let row = |i: usize| (0..5).map(move |j| *points.get(i, j).unwrap());
    match walls {
        Walls::Plain => net.clone(),
        Walls::Weighted => {
            let weights = Net::new(2, 5, vec![2.0; 10]).unwrap();
            NurbsSurface::new(u, v, points.clone(), Some(weights)).unwrap()
        }
        Walls::Dense => {
            let at: Vec<f64> = (0..=16).map(|i| f64::from(i) / 16.0).collect();
            let knots = [&[0.0], &at[..], &[1.0]].concat();
            let points = at
                .iter()
                .flat_map(|t| {
                    row(0)
                        .zip(row(1))
                        .map(move |(p, q)| [0, 1, 2].map(|c| p[c] * (1.0 - t) + q[c] * t))
                })
                .collect();
            let net = Net::new(17, 5, points).unwrap();
            NurbsSurface::new(KnotVector::new(1, knots).unwrap(), v, net, None).unwrap()
        }
    }
}

/// An upright prism 1 high and 10 deep, its walls spline faces but for the one under a lip `w`
/// thick that hangs over a notch at the end of `x`; moved by `far`.
fn lipped(w: f64, far: Vec3, walls: Walls, doc: Document) -> (Draft, [ShellId; 2]) {
    let outline = [
        [1.0, 0.0],
        [2.0, 0.0],
        [2.0, w],
        [-8.0, w],
        [-8.0, -10.0],
        [2.0, -10.0],
        [2.0, -2.0],
        [1.0, -2.0],
    ]
    .map(|[x, y]| [x + far.x, y + far.y]);
    let mut d = bowed_prism(&outline, 1.0, (0.0, [0.0, 1.0]), &doc).unwrap();
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for &id in &faces {
        let rec = d.face_mut(id).unwrap();
        let Surface::Nurbs(net) = &rec.surface else {
            continue;
        };
        let net = wall(net, walls);
        rec.surface = Surface::Nurbs(Arc::new(net));
    }
    let under = Point3::new(1.0 + far.x, far.y, 0.0);
    let frame = Frame::new(under, -Vec3::Y, Vec3::X).unwrap();
    let first = d.face_mut(faces[0]).unwrap();
    first.surface = Surface::Plane(Plane::new(frame));
    let sides = first.sides;
    d.transform(&Affine::translation(Vec3::new(0.0, 0.0, far.z)), &doc)
        .unwrap();
    (d, sides)
}

fn swapped(mut d: Draft) -> Draft {
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for id in faces {
        d.face_mut(id).unwrap().sides.reverse();
    }
    d
}

#[test]
fn a_thin_lip_far_out_does_not_turn_the_solid_inside_out() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for y in [0.0, 1e5, 1e6, -1e6, 1e7] {
        for w in SIZES {
            for far in [Vec3::new(0.0, y, 0.0), Vec3::new(y, y, y)] {
                for turn in [0.0, 0.6, std::f64::consts::PI, -2.0] {
                    for walls in [Walls::Plain, Walls::Weighted, Walls::Dense] {
                        let (mut d, sides) = lipped(w, far, walls, doc);
                        let turn_z = Affine::rotation(Point3::ORIGIN, Vec3::Z, turn).unwrap();
                        d.transform(&turn_z, &doc).unwrap();
                        let what = format!("{far:?} w {w} turn {turn} walls {walls:?}");
                        let told = d.shells_enclose(&sides);
                        if told != [Some(false), Some(true)] {
                            wrong.push(format!("{what}: {told:?}"));
                        }
                        let back = swapped(d.clone());
                        let told = back.shells_enclose(&sides);
                        if told != [Some(true), Some(false)] {
                            wrong.push(format!("{what}, sides swapped: {told:?}"));
                        }
                        match d.finish_checking_all(&doc) {
                            Ok(_) => {}
                            Err(e) => wrong.push(format!("{what}: refused, {:?}", e.cause)),
                        }
                        match back.finish_checking_all(&doc) {
                            Err(e) if matches!(e.cause, FinishCause::Orientation(_)) => {}
                            Err(e) => wrong.push(format!("{what}, swapped: {:?}", e.cause)),
                            Ok(_) => wrong.push(format!("{what}, sides swapped: accepted")),
                        }
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong[..wrong.len().min(60)].join("\n")
    );
}

/// Wall charts turned by `chart` against the walls' own edges.
struct Bar {
    outline: Vec<[f64; 2]>,
    high: f64,
    chart: f64,
    caps_first: bool,
}

/// The straight prism of `bar`, all its faces planes and all its edges lines.
fn bar(bar: &Bar, doc: Document) -> (Draft, [ShellId; 2]) {
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let region = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(region)).unwrap();
    let n = bar.outline.len();
    let points = [0.0, bar.high].map(|z| {
        let at = |p: &[f64; 2]| Point3::new(p[0], p[1], z);
        bar.outline.iter().map(at).collect::<Vec<_>>()
    });
    let ids = [0, 1].map(|k| {
        let mut add = |p: &Point3| d.add_vertex(VertexRecord::new(*p)).unwrap();
        points[k].iter().map(&mut add).collect::<Vec<_>>()
    });
    let mut line = |(a, b): (usize, usize), (i, j): (usize, usize)| {
        let (p, q) = (points[a][i], points[b][j]);
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(p, q - p).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        d.add_edge(EdgeGeom::new(shape, [ids[a][i], ids[b][j]]))
            .unwrap()
    };
    let next = |i: usize| (i + 1) % n;
    let rims = [0, 1].map(|k| {
        (0..n)
            .map(|i| line((k, k), (i, next(i))))
            .collect::<Vec<_>>()
    });
    let ups: Vec<_> = (0..n).map(|i| line((0, 1), (i, i))).collect();
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let mut walls = Vec::new();
    for i in 0..n {
        let p = points[0][i];
        let x: Vec3 = *(points[0][next(i)] - p).normalized().unwrap();
        let frame = Frame::new(p, x.cross(Vec3::Z), x + Vec3::Z * bar.chart).unwrap();
        let uses = vec![
            (rims[0][i], fw),
            (ups[next(i)], fw),
            (rims[1][i], rv),
            (ups[i], rv),
        ];
        walls.push((frame, uses));
    }
    let low = Frame::new(points[0][0], -Vec3::Z, Vec3::X).unwrap();
    let top = Frame::new(points[1][0], Vec3::Z, Vec3::X).unwrap();
    let caps = vec![
        (low, rims[0].iter().rev().map(|&e| (e, rv)).collect()),
        (top, rims[1].iter().map(|&e| (e, fw)).collect()),
    ];
    let faces = if bar.caps_first {
        [caps, walls]
    } else {
        [walls, caps]
    };
    for (frame, uses) in faces.into_iter().flatten() {
        let plane = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))
            .unwrap();
    }
    (d, [outside, inside])
}

/// What is wrong with the sides of `d`, as drawn and with every face's sides exchanged.
fn faults(d: &Draft, sides: [ShellId; 2], doc: Document) -> Vec<String> {
    let mut wrong = Vec::new();
    for (d, turned) in [(d.clone(), false), (swapped(d.clone()), true)] {
        let told = d.shells_enclose(&sides);
        if told != [Some(turned), Some(!turned)] {
            wrong.push(format!("swapped {turned}: {told:?}"));
        }
        match d.finish_checking_all(&doc) {
            Ok(_) if turned => wrong.push("swapped: accepted".to_owned()),
            Err(e) if !(turned && matches!(e.cause, FinishCause::Orientation(_))) => {
                wrong.push(format!("swapped {turned}: {:?}", e.cause));
            }
            _ => {}
        }
    }
    wrong
}

/// A bar is long beside the cube root of what it holds, so its volume alone may count as nothing.
#[test]
fn a_thin_bar_inside_out_is_refused_whatever_its_charts() {
    let doc = Document::default();
    let square: &[[f64; 2]] = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let channel: &[[f64; 2]] = &[
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 3.0],
        [2.0, 3.0],
        [2.0, 1.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [0.0, 3.0],
    ];
    let mut wrong = Vec::new();
    for outline in [square, channel] {
        for high in [1e3, 1e4, 1e5, 1e6] {
            for width in [4e-7 * high, 1.5e-6 * high] {
                let at = |p: &[f64; 2]| p.map(|x| high / 100.0 + width * x);
                let outline: Vec<_> = outline.iter().map(at).collect();
                for chart in [0.0, 1e-12, 5e-12, 2e-11, 1e-6, 0.3] {
                    for caps_first in [false, true] {
                        for turn in [0.0, 0.6] {
                            let part = Bar {
                                outline: outline.clone(),
                                high,
                                chart,
                                caps_first,
                            };
                            let (mut d, sides) = bar(&part, doc);
                            let axis = Vec3::new(1.0, 2.0, 0.5);
                            let turned = Affine::rotation(Point3::ORIGIN, axis, turn).unwrap();
                            d.transform(&turned, &doc).unwrap();
                            for fault in faults(&d, sides, doc) {
                                wrong.push(format!(
                                    "{} sides high {high} width {width} chart {chart} caps first \
                                     {caps_first} turn {turn}: {fault}",
                                    outline.len()
                                ));
                            }
                        }
                    }
                }
                for turn in [0.0, 0.6] {
                    let mut d = bowed_prism(&outline, high, (0.0, [0.0, high]), &doc).unwrap();
                    let sides = d.faces().next().unwrap().record().sides;
                    let axis = Vec3::new(1.0, 2.0, 0.5);
                    d.transform(&Affine::rotation(Point3::ORIGIN, axis, turn).unwrap(), &doc)
                        .unwrap();
                    for fault in faults(&d, sides, doc) {
                        wrong.push(format!(
                            "splines, {} sides high {high} width {width} turn {turn}: {fault}",
                            outline.len()
                        ));
                    }
                }
            }
        }
    }
    let shown = wrong[..wrong.len().min(60)].join("\n");
    assert!(wrong.is_empty(), "{} wrong:\n{shown}", wrong.len());
}

/// Two coincident faces hold nothing, so neither way round is wrong.
#[test]
fn two_coincident_faces_have_no_side() {
    let doc = Document::default();
    for turn in [0.0, 0.6, 2.0] {
        let outline = vec![[10.0, 10.0], [14.0, 10.0], [14.0, 13.0], [10.0, 13.0]];
        let part = Bar {
            outline,
            high: 1.0,
            chart: 0.0,
            caps_first: true,
        };
        let (block, _) = bar(&part, doc);
        let low = block.faces().next().unwrap().record().clone();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let region = d.add_region(true).unwrap();
        let inside = d.add_shell(ShellRecord::new(region)).unwrap();
        let mut ends = std::collections::BTreeMap::new();
        let mut rim = Vec::new();
        for u in &low.loops[0].uses {
            let edge = block.edge(u.edge).unwrap();
            let ids = edge.ends().map(|v| {
                *ends.entry(v).or_insert_with(|| {
                    let p = block.vertex(v).unwrap().point();
                    d.add_vertex(VertexRecord::new(p)).unwrap()
                })
            });
            let shape = edge.shape().unwrap().clone();
            rim.push((d.add_edge(EdgeGeom::new(shape, ids)).unwrap(), u.sense));
        }
        let back: Vec<_> = rim.iter().rev().map(|&(e, s)| (e, s.reversed())).collect();
        let Surface::Plane(plane) = &low.surface else {
            unreachable!()
        };
        let f = plane.frame();
        let up = Frame::new(f.origin(), -*f.z(), *f.x()).unwrap();
        for (frame, uses) in [(*f, rim), (up, back)] {
            let plane = Surface::Plane(Plane::new(frame));
            let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
            d.add_face(FaceRecord::new(plane, [outside, inside], loops))
                .unwrap();
        }
        let axis = Vec3::new(1.0, 2.0, 0.5);
        d.transform(&Affine::rotation(Point3::ORIGIN, axis, turn).unwrap(), &doc)
            .unwrap();
        for d in [d.clone(), swapped(d)] {
            assert_eq!(d.shells_enclose(&[outside, inside]), [None, None], "{turn}");
            d.finish_checking_all(&doc).map_err(|e| e.cause).unwrap();
        }
    }
}

/// The solid of flat faces over `points`, each face's corners counterclockwise from outside.
fn solid(points: &[Point3], faces: &[Vec<usize>], doc: Document) -> (Draft, [ShellId; 2]) {
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let region = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(region)).unwrap();
    let ids: Vec<_> = points
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let mut edges = std::collections::BTreeMap::new();
    for face in faces {
        let mut uses = Vec::new();
        let mut normal = Vec3::ZERO;
        for (&a, &b) in face.iter().zip(face.iter().cycle().skip(1)) {
            normal += (points[a] - points[face[0]]).cross(points[b] - points[face[0]]);
            let (i, j) = (a.min(b), a.max(b));
            let edge = *edges.entry((i, j)).or_insert_with(|| {
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(points[i], points[j] - points[i]).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                d.add_edge(EdgeGeom::new(shape, [ids[i], ids[j]])).unwrap()
            });
            let sense = if a < b {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            uses.push((edge, sense));
        }
        let along = points[face[1]] - points[face[0]];
        let frame = Frame::new(points[face[0]], normal, along).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))
            .unwrap();
    }
    (d, [outside, inside])
}

/// A thin bar with a star for its section and a valley across either end: no face's plane has the
/// whole bar on one side, so only the sign of its volume tells.
#[test]
fn a_thin_star_bar_without_a_support_is_told_by_its_volume() {
    let doc = Document::default();
    let star = [
        [1.0, 0.0],
        [0.3, 0.3],
        [0.0, 1.0],
        [-0.3, 0.3],
        [-1.0, 0.0],
        [-0.3, -0.3],
        [0.0, -1.0],
        [0.3, -0.3],
    ];
    let mut faces: Vec<Vec<usize>> = (0..8)
        .map(|i| vec![i, (i + 1) % 8, (i + 1) % 8 + 8, i + 8])
        .collect();
    faces.push(vec![10, 11, 12, 13, 14]);
    faces.push(vec![14, 15, 8, 9, 10]);
    faces.push(vec![6, 5, 4, 3, 2]);
    faces.push(vec![2, 1, 0, 7, 6]);
    let mut wrong = Vec::new();
    for (high, width) in [(1e3, 4e-4), (1e4, 4e-3), (1e5, 0.04)] {
        for turn in [0.0, 0.6] {
            let at = |top: bool| {
                star.map(|[x, y]: [f64; 2]| {
                    let rise = width * x.abs();
                    let z = if top { high + rise } else { -rise };
                    Point3::new(10.0 + width * x, 10.0 + width * y, z)
                })
            };
            let points = [at(false), at(true)].concat();
            let (mut d, sides) = solid(&points, &faces, doc);
            let axis = Vec3::new(1.0, 2.0, 0.5);
            d.transform(&Affine::rotation(Point3::ORIGIN, axis, turn).unwrap(), &doc)
                .unwrap();
            for fault in faults(&d, sides, doc) {
                wrong.push(format!("high {high} turn {turn}: {fault}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
