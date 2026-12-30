// Written for solidcorex. Apache-2.0.
//! A ruled strip that starts on a generator of a quarter cylinder, or beside the cylinder: short
//! rulings stay inside it, long ones come out through it again.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};
use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, Edge, EdgeGeom, EdgeId, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
    op::{Cx, NoTrace, Scratch, Settings},
};
use scx_curve::{Curve2, Line, Line2};
use scx_num::{
    extent1d::Extent1d,
    frame::{
        Frame,
        Sense::{self, Forward, Reversed},
    },
    units::Length,
    vector2d::Point2,
    vector3d::Point3,
};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Cylinder;

use super::*;

/// How the strip's net is stored.
#[derive(Clone, Copy, Debug)]
enum Stored {
    /// Degree 3 along the edge, then 1.
    Cubic,
    /// Degree 7 along the edge, then 1.
    Raised,
    /// Degree 1, then 3 along the edge.
    Turned,
}

fn unit() -> Extent1d {
    Extent1d::new(0., 1.).unwrap()
}

fn path(id: EdgeId, sense: Sense, a: [f64; 2], b: [f64; 2]) -> EdgeUse {
    let p = Point2::new(a[0], a[1]);
    let curve = Curve2::Line(Line2::new(p, Point2::new(b[0], b[1]) - p).unwrap());
    EdgeUse::new(
        id,
        sense,
        UseGeom::Pcurve {
            curve,
            interval: unit(),
        },
    )
}

fn vertex(d: &mut Draft, p: [f64; 3]) -> VertexId {
    d.add_vertex(VertexRecord::new(Point3::from_array(p)))
        .unwrap()
}

fn edge(d: &mut Draft, curve: Curve, ends: [VertexId; 2]) -> EdgeId {
    let shape = EdgeShape::Curve {
        curve,
        interval: unit(),
    };
    d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
}

fn straight(d: &mut Draft, [a, b]: [[f64; 3]; 2], ends: [VertexId; 2]) -> EdgeId {
    let [p, q] = [a, b].map(Point3::from_array);
    let line = Line::new(p, q - p).unwrap();
    edge(d, Curve::Line(line), ends)
}

/// The quarter of radius 1 and height 1 over `x, y >= 0`, and a strip whose rulings leave the
/// generator at `x = 1`, moved by `off` along x, towards the middle of the quarter. A ruling is
/// `share` of the way across at each of the strip's four rows, so past 1 it is through the wall.
/// The generator is one edge of both where `off` is zero.
fn bodies(share: [f64; 4], off: f64, stored: Stored) -> (Brep, Vec<EdgeId>) {
    let height = |i: usize| i as f64 / 3.;
    let start: [[f64; 3]; 4] = std::array::from_fn(|i| [1. + off, 0., height(i)]);
    let end: [[f64; 3]; 4] = std::array::from_fn(|i| {
        let along = share[i];
        [
            1. + off + along * (FRAC_1_SQRT_2 - 1.),
            along * FRAC_1_SQRT_2,
            height(i),
        ]
    });
    let cubic = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    let rail = |p: [[f64; 3]; 4]| {
        let c = NurbsCurve::new(cubic.clone(), p.to_vec(), None).unwrap();
        match stored {
            Stored::Raised => c.elevate(4).unwrap(),
            Stored::Cubic | Stored::Turned => c,
        }
    };
    let [a, b] = [rail(start), rail(end)];
    let across = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let (along, n) = (a.knot_vector().clone(), a.points().len());
    let turned = matches!(stored, Stored::Turned);
    let net = if turned {
        let points = [a.points(), b.points()].concat();
        NurbsSurface::new(across, along, Net::new(2, n, points).unwrap(), None)
    } else {
        let points = a
            .points()
            .iter()
            .zip(b.points())
            .flat_map(|(&p, &q)| [p, q]);
        NurbsSurface::new(
            along,
            across,
            Net::new(n, 2, points.collect()).unwrap(),
            None,
        )
    }
    .unwrap();

    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    // the strip: its two rails and the rulings at its ends
    let v = [start[0], start[3], end[0], end[3]].map(|p| vertex(&mut d, p));
    let curve = |c: NurbsCurve<3>| Curve::Nurbs(Arc::new(c));
    let near = edge(&mut d, curve(a), [v[0], v[1]]);
    let far = edge(&mut d, curve(b), [v[2], v[3]]);
    let low = straight(&mut d, [start[0], end[0]], [v[0], v[2]]);
    let high = straight(&mut d, [start[3], end[3]], [v[1], v[3]]);
    let uses = if turned {
        vec![
            path(low, Forward, [0., 0.], [1., 0.]),
            path(far, Forward, [1., 0.], [1., 1.]),
            path(high, Reversed, [0., 1.], [1., 1.]),
            path(near, Reversed, [0., 0.], [0., 1.]),
        ]
    } else {
        vec![
            path(near, Forward, [0., 0.], [1., 0.]),
            path(high, Forward, [1., 0.], [1., 1.]),
            path(far, Reversed, [0., 1.], [1., 1.]),
            path(low, Reversed, [0., 0.], [0., 1.]),
        ]
    };
    let face = |d: &mut Draft, shell, surface, uses| {
        d.add_face(FaceRecord::new(
            surface,
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    };
    face(&mut d, shell, Surface::Nurbs(Arc::new(net)), uses);

    // the quarter, on the strip's own edge or on one of its own
    let wall = Cylinder::new(Frame::WORLD, Length::from_mm(1.), Forward).unwrap();
    let foot = [[1., 0., 0.], [1., 0., 1.]];
    let ends = [[0., 1., 0.], [0., 1., 1.]];
    let (side, w) = if off == 0. {
        (near, [v[0], v[1]])
    } else {
        let w = foot.map(|p| vertex(&mut d, p));
        (straight(&mut d, foot, w), w)
    };
    let e = ends.map(|p| vertex(&mut d, p));
    let back = straight(&mut d, ends, e);
    let arc = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let rim = |d: &mut Draft, z: f64, ends| {
        let points = vec![[1., 0., z], [1., 1., z], [0., 1., z]];
        let c = NurbsCurve::new(arc.clone(), points, Some(vec![1., FRAC_1_SQRT_2, 1.]));
        edge(d, curve(c.unwrap()), ends)
    };
    let base = rim(&mut d, 0., [w[0], e[0]]);
    let top = rim(&mut d, 1., [w[1], e[1]]);
    let uses = vec![
        path(base, Forward, [0., 0.], [FRAC_PI_2, 0.]),
        path(back, Forward, [FRAC_PI_2, 0.], [FRAC_PI_2, 1.]),
        path(top, Reversed, [0., 1.], [FRAC_PI_2, 1.]),
        path(side, Reversed, [0., 0.], [0., 1.]),
    ];
    let shell = if off == 0. {
        shell
    } else {
        d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap()
    };
    face(&mut d, shell, Surface::Cylinder(wall), uses);
    let body = d
        .finish(&Document::default())
        .map_err(|e| e.cause)
        .unwrap()
        .0;
    let two = body.edges().filter(|e| e.fins().len() == 2);
    let shared = two.map(Edge::id).collect();
    (body, shared)
}

/// The proof in both orders, and then the check itself.
fn asked(share: [f64; 4], off: f64, stored: Stored, clear: bool) {
    let (body, shared) = bodies(share, off, stored);
    let case = format!("{share:?} {off} {stored:?}");
    assert_eq!(shared.len(), usize::from(off == 0.), "{case}");
    let mut faces = body.faces();
    let (a, b) = (faces.next().unwrap(), faces.next().unwrap());
    let stop = Stop::new();
    for (one, two) in [(a, b), (b, a)] {
        let mut work = Budget::unlimited();
        let proof = prove(one, two, &shared, 1e-5, &mut work, &stop);
        assert_eq!(proof.is_some(), clear, "{case}");
        // one unit short of what it takes, it claims nothing and says that it ran out
        let mut short = Budget::new(work.used() - 1);
        assert!(
            prove(one, two, &shared, 1e-5, &mut short, &stop).is_none(),
            "{case}"
        );
        assert!(!clear || short.used() > short.limit(), "{case}");
    }
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new(), Scratch::default());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = crate::faces_cross(&body, &mut cx).unwrap();
    assert!(found.undecided.is_empty(), "{case}: {:?}", found.undecided);
    if clear {
        assert!(found.list.is_empty(), "{case}: {:?}", found.list);
    } else {
        let one = matches!(&found.list[..], [crate::Finding::FacesCross { .. }]);
        assert!(one, "{case}: {:?}", found.list);
    }
}

#[test]
fn a_strip_on_the_walls_edge_that_comes_out_through_the_wall_is_found() {
    for stored in [Stored::Cubic, Stored::Raised, Stored::Turned] {
        asked([0.4; 4], 0., stored, true);
        asked([1.4; 4], 0., stored, false);
        // its two end rulings stay inside, its middle comes out
        asked([0.4, 2., 2., 0.4], 0., stored, false);
    }
}

#[test]
fn a_strip_beside_the_wall_is_clear_only_where_no_ruling_reaches_it() {
    for stored in [Stored::Cubic, Stored::Raised, Stored::Turned] {
        // from 0.5 outside, and from 0.3 inside, far short of the wall
        asked([0.4; 4], 0.5, stored, true);
        asked([0.4; 4], -0.3, stored, true);
        asked([2.; 4], -0.3, stored, false);
        asked([0.4, 4., 4., 0.4], -0.3, stored, false);
    }
}
