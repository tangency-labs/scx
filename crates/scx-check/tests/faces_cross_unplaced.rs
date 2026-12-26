// Written for solidcorex. Apache-2.0.
//! Two faces whose surfaces cross where the intersector cannot say (row `PF7605`): a net with a
//! side written as one point, at `x = 2^36`, is moved as that point, `7.6e-6` at most off the net
//! as stored, and beside a plane leaning `1.2e-4` from it that moves the crossing by hundredths of
//! a millimetre. The branch then claims its distance from both surfaces alone. The faces cross
//! by half their width there, so the check may not call them clean.
//!
//! The faces share no edge and no vertex and are of one shell, so no crease, band or touch rule
//! answers for the intersector, and each case asks it the same pair first, so that the branch
//! the check reads is the one the case is about.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, Given, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::{Finding, Findings, Undecided, Why, faces_cross};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_ssi::analytic::Contact;
use scx_ssi::general::{CurveBound, Traced, intersect};
use scx_surface::{Plane, Surface};

/// `2^36`, where neighbouring numbers are `2^-16` apart.
const FAR: f64 = 68_719_476_736.0;
/// The lean the intersector cannot place the crossing at: `2^-12` over the 2 mm of a face,
/// so the faces' corners are numbers.
const LEAN: f64 = 1.0 / 8192.0;

/// A face to be: its surface, its uv box, and the values of u it turns at inside that.
struct Side {
    surface: Surface,
    uv: [[f64; 2]; 2],
    turns: Vec<f64>,
}

/// The net through `rows`, each a line along z from `-half` to `half` at `x = far + 1 + dx` and `y`;
/// the first is one point, its weight `1 + 2^-17`.
fn net(far: f64, rows: &[[f64; 3]], uv: [f64; 2]) -> Side {
    let n = rows.len();
    let points = rows
        .iter()
        .flat_map(|&[dx, y, half]| [-half, half].map(|z| [far + 1.0 + dx, y, z]))
        .collect();
    let mut weights = vec![1.0; 2 * n];
    weights[..2].fill(1.0 + 1.0 / 131_072.0);
    let mut ku: Vec<f64> = (0..n).map(|i| i as f64).collect();
    ku.insert(0, 0.0);
    ku.push((n - 1) as f64);
    let surface = NurbsSurface::new(
        KnotVector::new(1, ku).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 2, points).unwrap(),
        Some(Net::new(n, 2, weights).unwrap()),
    )
    .unwrap();
    let turns = (1..n - 1).map(|i| i as f64);
    Side {
        surface: surface.into(),
        uv: [uv, [0.0, 1.0]],
        turns: turns.filter(|t| (uv[0]..uv[1]).contains(t)).collect(),
    }
}

/// The wedge from a point at `y = 0` to a line 2 long at `y = 2`, over the middle half of it.
fn wedge(far: f64) -> Side {
    net(far, &[[0.0, 0.0, 0.0], [0.0, 2.0, 1.0]], [0.25, 0.75])
}

/// The plane through `y = 1` of the wedge's own, leaning `lean` from it, over `y` in `ys` about.
fn leaning(far: f64, lean: f64, ys: [f64; 2]) -> Side {
    let o = Point3::new(far + 1.0, 1.0, 0.0);
    let frame = Frame::new(o, Vec3::new(1.0, lean, 0.0), Vec3::new(-lean, 1.0, 0.0)).unwrap();
    Side {
        surface: Surface::Plane(Plane::new(frame)),
        uv: [ys.map(|y| y - 1.0), [-3.0, 3.0]],
        turns: Vec::new(),
    }
}

/// The two faces in that order, in one shell: a wire from a corner of one to a corner of the other
/// joins them, which bounds neither.
fn body(sides: [&Side; 2]) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut firsts = Vec::new();
    for Side { surface, uv, turns } in sides {
        let [[u0, u1], [v0, v1]] = *uv;
        let at = |u: f64, v: f64| surface.point(Point2::new(u, v));
        let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        let vs = corners.map(|[u, v]| d.add_vertex(VertexRecord::new(at(u, v))).unwrap());
        firsts.push(vs[0]);
        // each side in the chart along its growing parameter, through the turns
        let mut along = |across: bool, on: f64, ends: [usize; 2]| {
            let ts = if across {
                vec![v0, v1]
            } else {
                [&[u0], &turns[..], &[u1]].concat()
            };
            let (lo, hi) = (ts[0], ts[ts.len() - 1]);
            let points = ts
                .iter()
                .map(|&t| if across { at(on, t) } else { at(t, on) });
            let points = points.map(Point3::to_array).collect();
            let kv = KnotVector::new(1, [&[lo], &ts[..], &[hi]].concat()).unwrap();
            let interval = Extent1d::new(lo, hi).unwrap();
            let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()));
            let shape = EdgeShape::Curve { curve, interval };
            let edge = d
                .add_edge(EdgeGeom::new(shape, ends.map(|k| vs[k])))
                .unwrap();
            let (from, by) = if across {
                (Point2::new(on, 0.0), Vec2::new(0.0, 1.0))
            } else {
                (Point2::new(0.0, on), Vec2::new(1.0, 0.0))
            };
            let pcurve = Curve2::Line(Line2::new(from, by).unwrap());
            (edge, pcurve, interval)
        };
        let round = [
            (along(false, v0, [0, 1]), Sense::Forward),
            (along(true, u1, [1, 2]), Sense::Forward),
            (along(false, v1, [3, 2]), Sense::Reversed),
            (along(true, u0, [0, 3]), Sense::Reversed),
        ];
        let uses = round.iter().map(|((e, ..), s)| (*e, *s)).collect();
        let given: Vec<Given> = round
            .into_iter()
            .map(|((edge, pcurve, interval), sense)| Given {
                edge,
                sense,
                pcurve,
                interval,
                bound: None,
            })
            .collect();
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let (loops, _) = d
            .fitted_loops(surface, &[uses], &given, &doc, Proofs::Prove, budget, &stop)
            .unwrap();
        d.add_face(FaceRecord::new(surface.clone(), [shell, shell], loops))
            .unwrap();
    }
    let ends = [firsts[0], firsts[1]];
    let [p, q] = ends.map(|v| d.vertex(v).unwrap().point());
    let shape = EdgeShape::Curve {
        curve: Curve::Line(Line::new(p, q - p).unwrap()),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let wire = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
    d.shell_mut(shell).unwrap().wires.push(wire);
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The pair as the intersector answers it, asked as the check asks it.
fn traced(b: &Brep) -> Traced {
    let faces: Vec<_> = b.faces().collect();
    let [f, g] = faces[..] else {
        panic!("two faces")
    };
    let e: [Extent2d; 2] = [f, g].map(|f| f.uv_box().unwrap());
    let accs = [f, g].map(|f| f.accuracy().unwrap_or(Accuracy::ZERO));
    intersect(
        f.surface(),
        &e[0],
        g.surface(),
        &e[1],
        accs,
        b.resolution(),
        Length::from_mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// How many branches cross at a place claimed, and how many at none.
fn crossings(t: &Traced) -> [usize; 2] {
    let of = |placed: bool| {
        let crosses = t
            .branches
            .iter()
            .filter(|b| b.contact() == Contact::Transversal);
        crosses
            .filter(|b| matches!(b.certificate.curve, CurveBound::ToIntersection(_)) == placed)
            .count()
    };
    [of(true), of(false)]
}

fn checked(b: &Brep) -> Findings {
    let (doc, settings, stop) = (Document::default(), Settings::default(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    faces_cross(b, &mut cx).unwrap()
}

/// The one crossing found, half the wedge's width deep, at `y` within `about`.
fn found(got: &Findings, about: [f64; 2]) {
    let [
        Finding::FacesCross {
            witness,
            depth,
            allowed,
            ..
        },
    ] = &got.list[..]
    else {
        panic!("{got:?}")
    };
    assert!(got.undecided.is_empty(), "{got:?}");
    assert!(depth.lower() > allowed.mm(), "{got:?}");
    assert!((about[0]..about[1]).contains(&witness.y), "{got:?}");
}

/// The crossing alone, either face first: undecided for its precision, over every depth. That
/// is the outcome of a scoring with nothing proved on an unsettled ask alone.
#[test]
fn a_crossing_of_no_place_leaves_the_faces_undecided() {
    let (a, b) = (wedge(FAR), leaning(FAR, LEAN, [0.0, 2.0]));
    for sides in [[&a, &b], [&b, &a]] {
        let body = body(sides);
        let t = traced(&body);
        assert_eq!(crossings(&t), [0, 1], "{t:?}");
        let got = checked(&body);
        assert!(got.list.is_empty(), "{got:?}");
        let [
            Undecided::FacesCross {
                depth,
                why: Why::Precision,
                ..
            },
        ] = &got.undecided[..]
        else {
            panic!("{got:?}")
        };
        assert!(
            depth.lower() == 0.0 && depth.upper() == f64::INFINITY,
            "{got:?}"
        );
    }
}

/// The same faces where the crossing is placed, by a steeper lean there or by the same lean near
/// the origin, are found crossing: nothing before the intersector answers for the pair.
#[test]
fn the_same_faces_crossing_at_a_place_are_found() {
    for (far, lean) in [(FAR, 256.0 * LEAN), (0.0, LEAN)] {
        let (a, b) = (wedge(far), leaning(far, lean, [0.0, 2.0]));
        for sides in [[&a, &b], [&b, &a]] {
            let body = body(sides);
            let t = traced(&body);
            assert_eq!(crossings(&t), [1, 0], "{t:?}");
            found(&checked(&body), [0.9, 1.1]);
        }
    }
}

/// Beside it a crossing that is placed: the net folds past `y = 2` and comes back through the
/// plane at `y` near 3.5. That one is found, and told as itself.
#[test]
fn a_crossing_with_a_place_beside_one_with_none_is_found() {
    let fold = 1.0 / 64.0;
    let rows = [
        [0.0, 0.0, 0.0],
        [0.0, 2.0, 1.0],
        [fold, 3.0, 1.0],
        [-fold, 4.0, 1.0],
    ];
    let (a, b) = (
        net(FAR, &rows, [0.25, 2.75]),
        leaning(FAR, LEAN, [0.0, 5.0]),
    );
    for sides in [[&a, &b], [&b, &a]] {
        let body = body(sides);
        let t = traced(&body);
        assert_eq!(crossings(&t), [1, 1], "{t:?}");
        found(&checked(&body), [3.4, 3.6]);
    }
}
