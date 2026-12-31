// Written for solidcorex. Apache-2.0.
//! A block on a curved spline wall whose foot or slanted top rim is written otherwise than the wall:
//! other weights, more knots, a degree more. It is the same body, so its check is clean, and a
//! rim moved off the wall by a known distance is found however it is written.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexRecord,
};
use scx_check::{Finding, Findings, Scope};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

/// How a rim's spline is written.
#[derive(Clone, Copy, Debug)]
enum Written {
    AsTheWall,
    Weighted,
    MoreKnots,
    DegreeUp,
}
const ALL: [Written; 4] = [
    Written::AsTheWall,
    Written::Weighted,
    Written::MoreKnots,
    Written::DegreeUp,
];

const KNOTS: [f64; 11] = [0., 0., 0., 0., 0.3, 0.55, 0.8, 1., 1., 1., 1.];
const BULGE: [f64; 7] = [0., -1., 1., -0.5, 0.7, 0., 0.2];
/// The wall stands from 0 to this height, with a knot line at 0.55 of it.
const WALL: f64 = 8.;
/// The top plane falls from 4 at one end to 6 at the other, 10 further along.
const SLANT: f64 = 0.2;

fn top(x: f64) -> f64 {
    4. + SLANT * x
}

/// A rim over the wall's plan at the heights `z`, with one middle pole moved by `off`.
fn rim(z: impl Fn(f64) -> f64, written: Written, off: Vec3) -> Curve {
    let knots = KnotVector::new(3, KNOTS.to_vec()).unwrap();
    let poles: Vec<[f64; 3]> = plan().map(|[x, y]| [x, y, z(x)]).collect();
    let n = poles.len();
    let c = match written {
        Written::Weighted => NurbsCurve::new(knots, poles, Some(vec![2.; n])),
        _ => NurbsCurve::new(knots, poles, None),
    }
    .unwrap();
    let c = match written {
        Written::MoreKnots => c
            .insert_knot(0.37, 1)
            .unwrap()
            .insert_knot(0.71, 1)
            .unwrap(),
        Written::DegreeUp => c.elevate(1).unwrap(),
        _ => c,
    };
    let mut poles = c.points().to_vec();
    let mid = poles.len() / 2;
    for (x, d) in poles[mid].iter_mut().zip(off.to_array()) {
        *x += d;
    }
    let weights = c.weights().map(<[f64]>::to_vec);
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(c.knot_vector().clone(), poles, weights).unwrap(),
    ))
}

/// The wall's plan: `x` runs evenly with the parameter, from 0 to 10.
fn plan() -> impl Iterator<Item = [f64; 2]> {
    BULGE.iter().enumerate().map(|(i, &y)| {
        let x = KNOTS[i + 1..=i + 3].iter().sum::<f64>() / 0.3;
        [x, y]
    })
}

/// The block, its foot or its top rim (`slanted`) with a pole moved by `off`, and that edge. The uses
/// of the moved rim say how far it was moved, so that the body finishes; the edge says nothing of it.
fn block(slanted: bool, written: Written, off: Vec3) -> (Brep, EdgeId) {
    let ends: Vec<[f64; 2]> = plan().collect();
    let (a, b) = (ends[0], ends[ends.len() - 1]);
    let unit = Extent1d::new(0., 1.).unwrap();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let region = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(region)).unwrap();
    let corners = [a, b, [b[0], 6.], [a[0], 6.]];
    let low = corners.map(|[x, y]| Point3::new(x, y, 0.));
    let high = corners.map(|[x, y]| Point3::new(x, y, top(x)));
    let vl = low.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let vh = high.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let mut edge = |curve, ends| {
        let shape = EdgeShape::Curve {
            curve,
            interval: unit,
        };
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let line = |p: Point3, q: Point3| Curve::Line(Line::new(p, q - p).unwrap());
    let still = Vec3::ZERO;
    let (at_foot, at_top) = if slanted { (still, off) } else { (off, still) };
    let foot = edge(rim(|_| 0., written, at_foot), [vl[0], vl[1]]);
    let rise = edge(rim(top, written, at_top), [vh[0], vh[1]]);
    let next = |i: usize| (i + 1) % 4;
    let l = [1, 2, 3].map(|i| edge(line(low[i], low[next(i)]), [vl[i], vl[next(i)]]));
    let h = [1, 2, 3].map(|i| edge(line(high[i], high[next(i)]), [vh[i], vh[next(i)]]));
    let u = [0, 1, 2, 3].map(|i| edge(line(low[i], high[i]), [vl[i], vh[i]]));
    let (fw, rv) = (Sense::Forward, Sense::Reversed);

    let knots = KnotVector::new(3, KNOTS.to_vec()).unwrap();
    let up = KnotVector::new(1, vec![0., 0., 0.55, 1., 1.]).unwrap();
    let poles = plan()
        .flat_map(|[x, y]| [0., 0.55, 1.].map(|v| [x, y, WALL * v]))
        .collect();
    let net = Net::new(BULGE.len(), 3, poles).unwrap();
    let wall = Surface::Nurbs(Arc::new(NurbsSurface::new(knots, up, net, None).unwrap()));
    let (v0, v1) = (top(a[0]) / WALL, top(b[0]) / WALL);
    let trim = |p: [f64; 2], q: [f64; 2]| {
        let along = Vec2::new(q[0] - p[0], q[1] - p[1]);
        UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(Point2::from_array(p), along).unwrap()),
            interval: unit,
        }
    };
    let uses = vec![
        EdgeUse::new(foot, fw, trim([0., 0.], [1., 0.])),
        EdgeUse::new(u[1], fw, trim([1., 0.], [1., v1])),
        EdgeUse::new(rise, rv, trim([0., v0], [1., v1])),
        EdgeUse::new(u[0], rv, trim([0., 0.], [0., v0])),
    ];
    let loops = vec![LoopRecord::new(uses)];
    d.add_face(FaceRecord::new(wall, [outside, inside], loops))
        .unwrap();
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let flats = [
        (
            low[1],
            x,
            y,
            [(l[0], fw), (u[2], fw), (h[0], rv), (u[1], rv)],
        ),
        (
            low[2],
            y,
            x,
            [(l[1], fw), (u[3], fw), (h[1], rv), (u[2], rv)],
        ),
        (
            low[3],
            -x,
            y,
            [(l[2], fw), (u[0], fw), (h[2], rv), (u[3], rv)],
        ),
        (
            low[3],
            -z,
            x,
            [(l[2], rv), (l[1], rv), (l[0], rv), (foot, rv)],
        ),
        (
            high[3],
            Vec3::new(-SLANT, 0., 1.),
            Vec3::new(1., 0., SLANT),
            [(rise, fw), (h[0], fw), (h[1], fw), (h[2], fw)],
        ),
    ];
    let doc = Document::default();
    for (at, normal, along, uses) in flats {
        let plane = Surface::Plane(Plane::new(Frame::new(at, normal, along).unwrap()));
        let loops = d.exact_loops(&plane, &[uses.to_vec()], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))
            .unwrap();
    }
    let moved = if slanted { rise } else { foot };
    if off != still {
        let said = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1.01 * off.length())).unwrap(),
            basis: Basis::Measured,
        }));
        let faces: Vec<FaceId> = d.faces().map(|f| f.id()).collect();
        for f in faces {
            for lp in &mut d.face_mut(f).unwrap().loops {
                for u in lp.uses.iter_mut().filter(|u| u.edge == moved) {
                    u.bound = said.clone();
                }
            }
        }
    }
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, moved)
}

fn found(b: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Full).unwrap()
}

#[test]
fn a_rim_written_otherwise_than_its_wall_is_clean() {
    for slanted in [false, true] {
        for written in ALL {
            let (b, _) = block(slanted, written, Vec3::ZERO);
            let f = found(&b);
            assert!(f.list.is_empty(), "{slanted} {written:?}: {:?}", f.list);
            assert!(f.undecided.is_empty(), "{written:?}: {:?}", f.undecided);
        }
    }
}

/// A middle pole moves the rim by more than half of what it is moved itself, at a slant to the wall:
/// a fifth of 1e-4 is still past the resolution.
#[test]
fn a_rim_off_its_wall_is_found_however_it_is_written() {
    for slanted in [false, true] {
        for written in ALL {
            for off in [1e-4, 1e-2] {
                let (b, moved) = block(slanted, written, Vec3::Y * off);
                let f = found(&b);
                let seen = f.list.iter().any(|x| {
                    matches!(x, Finding::EdgeOffFace { edge, gap, .. }
                        if *edge == moved && gap.lower() > off / 5. && gap.lower() <= off)
                });
                assert!(seen, "{slanted} {written:?} {off}: {:?}", f.list);
            }
        }
    }
}
