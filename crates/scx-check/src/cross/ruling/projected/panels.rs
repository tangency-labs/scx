// Written for solidcorex. Apache-2.0.
//! Exercise the decision that lets a pair skip the intersection search.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]
use super::prove;
use scx_brep::{
    Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
    UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    frame::Sense::{Forward, Reversed},
    vector2d::{Point2, Vec2},
    vector3d::Point3,
};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use std::sync::Arc;

const LIMIT: f64 = 1e-5;
const ZONE: f64 = 1e-8;

type Grid = [[[f64; 3]; 3]; 3];

fn panel(gap: f64, sign: f64, bend: f64) -> Grid {
    [0., 0.5, 1.]
        .map(|u| [0., 0.5, 1.].map(|v| [gap + sign * u, v, if u == 0.5 { bend } else { 0. }]))
}

fn ribbon(rise: f64) -> Grid {
    [0., 0.5, 1.].map(|u| [[0., u, 0.], [0.125, u, rise], [0.25, u, -1.]])
}

// A panel has its rail on u=0. A joined ribbon has it on v=0.
// Use exact boundary curves, so no change in a trim can disguise a crossing.
fn check(a: Grid, b: Grid, joined: bool, expect: bool) {
    let knot = || KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let interval = Extent1d::new(0., 1.).unwrap();
    let mut d = Draft::new();
    let mut shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut shared = None;
    let mut faces = Vec::new();
    for (second, g) in [(false, a), (true, b)] {
        if second && !joined {
            shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        }
        let corners = [(0, 0), (2, 0), (2, 2), (0, 2)];
        let mut ids = Vec::new();
        for (i, (x, y)) in corners.into_iter().enumerate() {
            ids.push(if second && joined && i < 2 {
                let (_, ends): (_, [_; 2]) = shared.unwrap();
                ends[i]
            } else {
                d.add_vertex(VertexRecord::new(Point3::from_array(g[x][y])))
                    .unwrap()
            });
        }
        let mut contour = Vec::new();
        for (i, (lo, hi)) in [(0, 1), (1, 2), (2, 3), (0, 3)].into_iter().enumerate() {
            let (x, y) = corners[lo];
            let (s, t) = corners[hi];
            let rail = i == 3 && !(second && joined);
            let uses_rail = second && joined && i == 0;
            let edge = if uses_rail {
                shared.unwrap().0
            } else {
                let points = vec![g[x][y], g[(x + s) / 2][(y + t) / 2], g[s][t]];
                let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knot(), points, None).unwrap()));
                let ends = [ids[lo], ids[hi]];
                let id = d
                    .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                    .unwrap();
                if rail && joined {
                    shared = Some((id, ends));
                }
                id
            };
            let curve = if rail {
                Curve2::Nurbs(Arc::new(
                    NurbsCurve::new(knot(), vec![[0., 0.], [0., 0.5], [0., 1.]], None).unwrap(),
                ))
            } else {
                let uv = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)];
                let (x, y) = uv[lo];
                let (s, t) = uv[hi];
                Curve2::Line(Line2::new(Point2::new(x, y), Vec2::new(s - x, t - y)).unwrap())
            };
            contour.push(EdgeUse::new(
                edge,
                if i == 3 { Reversed } else { Forward },
                UseGeom::Pcurve { curve, interval },
            ));
        }
        let n = NurbsSurface::new(
            knot(),
            knot(),
            Net::new(3, 3, g.into_iter().flatten().collect()).unwrap(),
            None,
        )
        .unwrap();
        faces.push(
            d.add_face(FaceRecord::new(
                Surface::Nurbs(Arc::new(n)),
                [shell, shell],
                vec![LoopRecord::new(contour)],
            ))
            .unwrap(),
        );
    }
    let body = d
        .finish(&Document::default())
        .map_err(|e| e.cause)
        .unwrap()
        .0;
    let (a, b) = (body.face(faces[0]).unwrap(), body.face(faces[1]).unwrap());
    let edges = shared.map(|(id, _)| id);
    for (a, b) in [(a, b), (b, a)] {
        assert_eq!(
            prove(
                a,
                b,
                edges.as_slice(),
                LIMIT,
                ZONE,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .is_some(),
            expect
        );
    }
}

#[test]
fn the_strip_leaves_the_panel() {
    check(panel(0., 1., 0.), ribbon(-0.5), true, true);
}

#[test]
fn a_shallow_return_is_not_cleared() {
    // z(v) = 2h v(1-v) - v² crosses z=0 again at v=2h/(1+2h).
    check(panel(0., 1., 0.), ribbon(0.01), true, false);
}

#[test]
fn both_rail_allowances_come_off_the_separation() {
    let gap = LIMIT + 2. * ZONE;
    for (scale, expect) in [(1.01, true), (0.99, false)] {
        check(
            panel(0., 1., 0.),
            panel(-scale * gap, -1., 0.),
            false,
            expect,
        );
    }
}

#[test]
fn a_reversal_is_harmless_only_beyond_the_band() {
    check(panel(0., 1., 8.), ribbon(-0.5), true, true);
    check(panel(0., 1., -3.), ribbon(-0.5), true, false);
}
