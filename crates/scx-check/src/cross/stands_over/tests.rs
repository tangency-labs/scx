// Written for solidcorex. Apache-2.0.
//! Closed forms: the bilinear sheet `(4 (u + v), 5 (u - v), k u v)` and an upright wall whose upper
//! rim is the x axis from 0 to 9. They share the origin, where the sheet is tangent to the rim's
//! level. Over the wall's plane, `u = v`, the sheet's height is `k (x / 8)^2`: above the rim for a
//! positive `k`, and through the wall for a negative one.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
    VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::*;
use crate::Findings;

/// How the wall is written.
#[derive(Clone, Copy, Debug)]
enum Wall {
    Plane,
    /// Its normal the other way.
    Turned,
    Spline,
}

const WALLS: [Wall; 3] = [Wall::Plane, Wall::Turned, Wall::Spline];

fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// The bilinear sheet with corners `c` at `(0, 0)`, `(1, 0)`, `(1, 1)`, `(0, 1)`.
fn bilinear(c: [[f64; 3]; 4]) -> Surface {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, vec![c[0], c[3], c[1], c[2]]).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots(), knots(), net, None).unwrap(),
    ))
}

/// The two sheets as one body, the wall first where `wall_first`; the wall's rim
/// rises to `up` at its far end.
fn body(k: f64, wall: Wall, wall_first: bool, up: f64) -> Brep {
    let sheet = [[0.0; 3], [4.0, 5.0, 0.0], [8.0, 0.0, k], [4.0, -5.0, 0.0]];
    let stand = [[0.0; 3], [9.0, 0.0, up], [9.0, 0.0, -4.0], [0.0, 0.0, -4.0]];
    let unit = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let (on, trims) = match wall {
        Wall::Spline => (bilinear(stand), unit),
        Wall::Plane | Wall::Turned => {
            let way = if matches!(wall, Wall::Plane) {
                1.0
            } else {
                -1.0
            };
            let frame = Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, way, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            );
            let plane = Plane::new(frame.unwrap());
            // the frame's second axis is `way` times straight down
            (Surface::Plane(plane), stand.map(|p| [p[0], -way * p[2]]))
        }
    };
    // its loop runs the other way round too, from the same corner
    let round =
        |c: [[f64; 3]; 4], t: [[f64; 2]; 4]| ([c[0], c[3], c[2], c[1]], [t[0], t[3], t[2], t[1]]);
    let (stand, trims) = match wall {
        Wall::Turned => round(stand, trims),
        Wall::Plane | Wall::Spline => (stand, trims),
    };
    let mut faces = [(sheet, bilinear(sheet), unit), (stand, on, trims)];
    if wall_first {
        faces.reverse();
    }
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let shared = d.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    for (corners, surface, trims) in faces {
        let mut at = vec![shared];
        for &c in &corners[1..] {
            at.push(d.add_vertex(VertexRecord::new(point(c))).unwrap());
        }
        let mut uses = Vec::new();
        for i in 0..4 {
            let j = (i + 1) % 4;
            let (p, q) = (point(corners[i]), point(corners[j]));
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                interval: whole,
            };
            let edge = d.add_edge(EdgeGeom::new(shape, [at[i], at[j]])).unwrap();
            let [a, b] = [trims[i], trims[j]].map(|t: [f64; 2]| Point2::new(t[0], t[1]));
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
                interval: whole,
            };
            uses.push(EdgeUse::new(edge, Sense::Forward, geom));
        }
        d.add_face(FaceRecord::new(
            surface,
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn ask(b: &Brep, swapped: bool, budget: &mut Budget, stop: &Stop) -> Result<bool, Halt> {
    let faces: Vec<Face<'_>> = b.faces().collect();
    let pair = if swapped {
        [faces[1], faces[0]]
    } else {
        [faces[0], faces[1]]
    };
    let shared = b.vertices().find(|v| v.point() == Point3::ORIGIN).unwrap();
    let corner = Corner {
        vertex: shared.id(),
        at: shared.point(),
        reach: 1e-6,
        gap: 0.0,
        recorded: None,
        run: None,
    };
    meets_at_a_rim(pair, &[corner], (1e-5, 1e-6), budget, stop)
}

fn proved(b: &Brep, swapped: bool) -> bool {
    ask(b, swapped, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn found(b: &Brep) -> Findings {
    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    crate::faces_cross(b, &mut cx).unwrap()
}

/// The sheet over the rim, on each kind of wall, either face first, asked either way round.
#[test]
fn a_sheet_over_the_rim_is_proved() {
    for wall in WALLS {
        for first in [false, true] {
            let b = body(6.0, wall, first, 0.0);
            assert!(proved(&b, false) && proved(&b, true), "{wall:?} {first}");
            assert!(found(&b).is_clean(), "{wall:?} {first}");
        }
    }
}

/// A sheet that comes down through the wall is not proved, and the check finds the crossing.
#[test]
fn a_sheet_through_the_wall_is_found() {
    for wall in WALLS {
        for first in [false, true] {
            let b = body(-2.0, wall, first, 0.0);
            assert!(!proved(&b, false) && !proved(&b, true), "{wall:?} {first}");
            assert!(!found(&b).list.is_empty(), "{wall:?} {first}");
        }
    }
}

/// What the sheet comes under the rim by counts whole, and the resolution is the limit.
#[test]
fn a_sheet_under_the_rim_is_proved_up_to_the_allowance() {
    for wall in WALLS {
        for (k, holds) in [(-0.8e-5, true), (-1.1e-5, false)] {
            assert_eq!(
                proved(&body(k, wall, false, 0.0), false),
                holds,
                "{wall:?} {k:e}"
            );
        }
    }
}

/// So does what the rim rises over its corner by.
#[test]
fn a_rim_that_rises_is_measured_from_its_own_line() {
    // The heights are taken square to the rim, whichever way it runs, so the sheet's far sides, level
    // with the corner, are then under it.
    for wall in WALLS {
        assert!(!proved(&body(6.0, wall, false, 0.5), false), "{wall:?}");
        assert!(proved(&body(6.0, wall, false, 1e-6), false), "{wall:?}");
    }
}

/// The work it takes is enough for it and one unit less is not; a stop ends it as a stop.
#[test]
fn a_short_budget_and_a_stop_come_out_as_themselves() {
    for wall in WALLS {
        let b = body(6.0, wall, false, 0.0);
        let mut free = Budget::unlimited();
        assert!(ask(&b, false, &mut free, &Stop::new()).unwrap());
        let work = free.used();
        assert!(ask(&b, false, &mut Budget::new(work), &Stop::new()).unwrap());
        for short in 0..work {
            let got = ask(&b, false, &mut Budget::new(short), &Stop::new());
            assert!(matches!(got, Err(Halt::Exhausted)), "{wall:?} {short}");
        }
        let stop = Stop::new();
        stop.set();
        let got = ask(&b, false, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(Halt::Cancelled)), "{wall:?}");
    }
}
