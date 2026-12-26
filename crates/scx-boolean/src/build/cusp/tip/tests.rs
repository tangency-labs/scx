// Written for solidcorex. Apache-2.0.
//! A true pinch of two sharp ends at one point is no opened line's end, whatever its edges' uses say
//! within the zone (t2 1296M).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::build::cusp::open;
use crate::build::{Kept, Side};
use crate::cells::Membership;
use crate::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{
    Brep, Document, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord, UseGeom,
    VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};
use std::collections::BTreeMap;

const ZONE: f64 = 1e-5;

/// The block over |x|, |y| <= 1 from z = -3 up to the saddle z = 2 x y.
fn saddle(doc: Document) -> Brep {
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let region = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(region)).unwrap();
    // round from above, the bottom's four and the top's four
    let round = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let p: Vec<Point3> = (round.iter().map(|&[x, y]| Point3::new(x, y, -3.0)))
        .chain(round.iter().map(|&[x, y]| Point3::new(x, y, 2.0 * x * y)))
        .collect();
    let v: Vec<_> = (p.iter())
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let mut edges = BTreeMap::new();
    for i in 0..4 {
        for (a, b) in [(i, (i + 1) % 4), (4 + i, 4 + (i + 1) % 4), (i, 4 + i)] {
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::through(p[a], p[b]).unwrap()),
                interval: unit,
            };
            edges.insert(
                (a, b),
                d.add_edge(EdgeGeom::new(shape, [v[a], v[b]])).unwrap(),
            );
        }
    }
    let ring = |c: [usize; 4]| -> Vec<(EdgeId, Sense)> {
        (0..4)
            .map(|i| {
                let (a, b) = (c[i], c[(i + 1) % 4]);
                edges.get(&(a, b)).map_or_else(
                    || (edges[&(b, a)], Sense::Reversed),
                    |&e| (e, Sense::Forward),
                )
            })
            .collect()
    };
    let flats = [
        (0, -Vec3::Z, [0, 3, 2, 1]),
        (0, -Vec3::Y, [0, 1, 5, 4]),
        (1, Vec3::X, [1, 2, 6, 5]),
        (2, Vec3::Y, [2, 3, 7, 6]),
        (3, -Vec3::X, [3, 0, 4, 7]),
    ];
    for (at, out, c) in flats {
        let across = if out.z == 0.0 { Vec3::Z } else { Vec3::X };
        let plane = Surface::Plane(Plane::new(Frame::new(p[at], out, across).unwrap()));
        let loops = d.exact_loops(&plane, &[ring(c)], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))
            .unwrap();
    }
    let knots = || KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
    let rows = [4, 7, 5, 6].map(|i: usize| [p[i].x, p[i].y, p[i].z]);
    let net = Net::new(2, 2, rows.to_vec()).unwrap();
    let net = NurbsSurface::<3>::new(knots(), knots(), net, None).unwrap();
    let top = [4, 5, 6, 7];
    let uses = (ring(top).into_iter().enumerate())
        .map(|(i, (e, sense))| {
            let (mut a, mut b) = (p[top[i]], p[top[(i + 1) % 4]]);
            if sense == Sense::Reversed {
                (a, b) = (b, a);
            }
            let line = Line2::through(Point2::new(a.x, a.y), Point2::new(b.x, b.y)).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: unit,
            };
            EdgeUse::new(e, sense, geom)
        })
        .collect();
    d.add_face(FaceRecord::new(
        Surface::Nurbs(net.into()),
        [outside, inside],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&doc).unwrap().0
}

/// The saddle block less what is under z = 0 but for a wall on two of its sides: over the two
/// quarters x y > 0 two sharp ends of the one body are left, which meet at the origin alone.
#[test]
fn two_ends_of_a_saddle_that_meet_at_a_point_stay_one_vertex() {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = Frame::new(Point3::new(-0.6, -2.0, -4.0), Vec3::Z, Vec3::X).unwrap();
    let size = [2.6, 2.6, 4.0].map(Length::from_mm);
    let under = scx_testkit::bodies::made::block(&at, size, &doc)
        .unwrap()
        .body;
    let done = boolean(&saddle(doc), &under, BooleanOp::Subtract, &mut cx).unwrap();
    let here: Vec<VertexId> = (done.body.vertices())
        .filter(|v| v.point().distance(Point3::ORIGIN) < 1e-3)
        .map(scx_brep::Vertex::id)
        .collect();
    let &[v] = &here[..] else {
        panic!("{here:?}");
    };
    // the net's sections are sampled, which is another matter
    let said =
        (done.report.warnings.iter()).filter(|w| !matches!(w.kind, WarningKind::Sampled { .. }));
    let said: Vec<_> = said.map(|w| (w.entity, w.kind)).collect();
    assert!(
        matches!(&said[..], [(scx_brep::Entity::Vertex(at), WarningKind::Pinched { .. })] if *at == v),
        "{said:?}"
    );
    assert_eq!(done.body.lumps().count(), 1);

    // One use of each end on the plane z = 0 now lags behind its edge, by 0.75 zone at the far end.
    let mut d = done.body.edit();
    let ends: Vec<End> = (d.edges())
        .flat_map(|e| {
            let [a, b] = e.ends();
            [(a, (e.id(), 0)), (b, (e.id(), 1))]
        })
        .filter(|x| x.0 == v)
        .map(|x| x.1)
        .collect();
    assert_eq!(ends.len(), 4);
    let floor: Vec<FaceId> = (d.faces())
        .filter(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 0.0))
        .filter(|f| {
            f.uses()
                .any(|u| ends.iter().any(|x| x.0 == u.record().edge))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(floor.len(), 2);
    for &f in &floor {
        d.edit_face(f, |face| {
            let mut uses = face.loops.iter_mut().flat_map(|l| &mut l.uses);
            let (u, i) = uses
                .find_map(|u| {
                    let x = ends.iter().find(|x| x.0 == u.edge)?;
                    Some((u, x.1))
                })
                .unwrap();
            let UseGeom::Pcurve {
                curve: Curve2::Nurbs(c),
                interval,
            } = &u.geom
            else {
                panic!();
            };
            // drawn in about the origin, so that it lags evenly along the ray
            let ends = [interval.min(), interval.max()].map(|t| profile(u, t).unwrap());
            let (o, far) = (ends[i], ends[1 - i]);
            let less = 0.75 * ZONE / o.distance(far);
            let knots = c.knot_vector().clone();
            let points = c.points().iter();
            let points = points.map(|q| {
                let q = Point2::new(q[0], q[1]);
                let q = q + (o - q) * less;
                [q.x, q.y]
            });
            let lags = NurbsCurve::<2>::new(knots, points.collect(), None).unwrap();
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Nurbs(lags.into()),
                interval: *interval,
            };
            let e = u.edge;
            Some(e)
        })
        .unwrap()
        .unwrap();
    }
    let lag = ends.iter().filter(|&&x| parts(&d, x, ZONE) == Some(true));
    assert_eq!(lag.count(), 2);
    let kept: BTreeMap<FaceId, Kept> = (d.faces())
        .map(|f| {
            let side = if floor.contains(&f.id()) {
                Side::B
            } else {
                Side::A
            };
            let kept = Kept {
                side,
                of: f.id(),
                back: side == Side::B,
                both: None,
                cells: [Membership::NONE; 2],
            };
            (f.id(), kept)
        })
        .collect();
    let (edges, mut said) = (d.edges().count(), Vec::new());
    let mut budget = Budget::unlimited();
    // nor does another pair's mouth elsewhere make it one
    let far: Vec<_> = (d.faces())
        .filter(|f| !floor.contains(&f.id()))
        .map(|f| BTreeSet::from([f.id()]))
        .collect();
    let elsewhere = [[far[0].clone(), far[1].clone()]];
    for opened in [&[][..], &elsewhere[..]] {
        open(
            &mut d,
            &kept,
            opened,
            &BTreeMap::new(),
            ZONE,
            &mut said,
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!(said.is_empty(), "{said:?}");
        assert_eq!(d.edges().count(), edges);
        assert!(ends.iter().all(|&(e, i)| d.edge(e).unwrap().ends()[i] == v));
    }
}
