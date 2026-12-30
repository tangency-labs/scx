// Written for solidcorex. Apache-2.0.
//! [`squeezed_into`] (PF1853, the pin's `operand_tolerances::squeezed_into_balls`, #4102):
//! a part less itself with a short edge inside its corner's accuracy, the pin's test
//! `a_part_less_itself_with_a_short_edge_inside_its_corners_tolerance_is_empty`. The caller
//! squeezes each operand against the other before the Boolean, as the pin's ops do; without
//! it the Boolean refuses the chain (`ChainCutTwice`).
//!
//! The part is the 10 mm cube with its top front edge (y = 10, z = 10) and its right front
//! edge (x = 10, y = 10) chamfered 1 mm: the planes y + z = 19 and x + y = 19. Its right
//! face leans in by `t` = 1.06e-5 (x = 10 - t z), so the right face, the top chamfer and the
//! side chamfer meet at q = (10 - t z2, 19 - z2, z2), z2 = 10 / (1 + t), 1.5e-4 from
//! p = (10 - 10 t, 9, 10), where the right face, the top and the top chamfer meet. Built,
//! the right face has the edge p q, 1.5e-4 long. The other part has one vertex at the
//! middle of p and q, of accuracy 2e-4, where its four edges' lines still end at p or q and
//! its faces lie on the same planes. The two are one part within their accuracies, so each
//! takes the other away whole.
//!
//! Squeezed against the one-corner part, the built part's edge p q goes, p and q are one
//! vertex at their middle, of the accuracy of their certified spread (7.5e-5 and its
//! rounding), and every face keeps its plane and every other edge its line.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{RepairError, squeezed_into};
use scx_surface::{Plane, Surface, pcurve_of};

fn recorded(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

/// The closed polyhedron bounded by `cycles` (corner indices, counter-clockwise seen from
/// outside) through `corners`: each face on the plane through its first, second and last
/// corner, straight edges over [0, 1]. Where `curve_ends` has `(corner, other, point)`, the
/// line of the edge from `corner` to `other` ends at `point` at `corner`'s end. Corner `i`
/// of `corner_accuracy` carries that accuracy, every other entity the resolution.
fn polyhedron(
    corners: &[Point3],
    cycles: &[&[usize]],
    corner_accuracy: Option<(usize, f64)>,
    curve_ends: &[(usize, usize, Point3)],
) -> Brep {
    let end_at = |c: usize, other: usize| {
        curve_ends
            .iter()
            .find(|&&(a, b, _)| (a, b) == (c, other))
            .map_or(corners[c], |&(_, _, p)| p)
    };
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    let mut vs: BTreeMap<usize, VertexId> = BTreeMap::new();
    for cycle in cycles {
        for &c in *cycle {
            vs.entry(c).or_insert_with(|| {
                let mut rec = VertexRecord::new(corners[c]);
                if let Some((i, acc)) = corner_accuracy
                    && i == c
                {
                    rec.accuracy = Some(recorded(acc));
                }
                d.add_vertex(rec).unwrap()
            });
        }
    }
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edges: BTreeMap<(usize, usize), (EdgeId, Curve)> = BTreeMap::new();
    for cycle in cycles {
        for k in 0..cycle.len() {
            let (a, b) = (cycle[k], cycle[(k + 1) % cycle.len()]);
            let key = (a.min(b), a.max(b));
            edges.entry(key).or_insert_with(|| {
                let (p, q) = (end_at(key.0, key.1), end_at(key.1, key.0));
                let curve = Curve::Line(Line::new(p, q - p).unwrap());
                let g = EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: unit,
                    },
                    [vs[&key.0], vs[&key.1]],
                );
                (d.add_edge(g).unwrap(), curve)
            });
        }
    }
    for cycle in cycles {
        let (o, x, l) = (
            corners[cycle[0]],
            corners[cycle[1]],
            corners[cycle[cycle.len() - 1]],
        );
        let frame = Frame::new(o, (x - o).cross(l - o), x - o).unwrap();
        let surface = Surface::Plane(Plane::new(frame));
        let mut uses = Vec::new();
        for k in 0..cycle.len() {
            let (a, b) = (cycle[k], cycle[(k + 1) % cycle.len()]);
            let key = (a.min(b), a.max(b));
            let (id, curve) = &edges[&key];
            let sense = if a < b {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let c2 = pcurve_of(curve, &surface, unit, Document::default().resolution()).unwrap();
            uses.push(EdgeUse::new(
                *id,
                sense,
                UseGeom::Pcurve {
                    curve: c2,
                    interval: unit,
                },
            ));
        }
        d.add_face(FaceRecord::new(
            surface,
            [outer, inner],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// The built part and the part with the corner p q one vertex.
fn parts() -> (Brep, Brep) {
    let t = 1.06e-5;
    let z2 = 10.0 / (1.0 + t);
    let (p, q) = (
        Point3::new(10.0 - 10.0 * t, 9.0, 10.0),
        Point3::new(10.0 - t * z2, 19.0 - z2, z2),
    );
    assert!((p.distance(q) - 1.5e-4).abs() < 1e-5, "{}", p.distance(q));
    let mid = Point3::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y), 0.5 * (p.z + q.z));
    let corners = |p: Point3, q: Point3| {
        [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 9.0, 0.0),
            Point3::new(9.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
            Point3::new(0.0, 0.0, 10.0),
            Point3::new(10.0 - 10.0 * t, 0.0, 10.0),
            p,
            Point3::new(0.0, 9.0, 10.0),
            Point3::new(9.0, 10.0, 9.0),
            Point3::new(0.0, 10.0, 9.0),
            q,
        ]
    };
    let built = polyhedron(
        &corners(p, q),
        &[
            &[0, 4, 3, 2, 1],   // bottom
            &[5, 6, 7, 8],      // top
            &[0, 1, 6, 5],      // back
            &[0, 5, 8, 10, 4],  // left
            &[4, 10, 9, 3],     // front
            &[8, 7, 11, 9, 10], // top chamfer
            &[3, 9, 11, 2],     // side chamfer
            &[1, 2, 11, 7, 6],  // right
        ],
        None,
        &[],
    );
    // the same faces with p and q one corner (7), each face's plane through corners as built
    let one_corner = polyhedron(
        &corners(mid, mid),
        &[
            &[0, 4, 3, 2, 1],
            &[5, 6, 7, 8],
            &[0, 1, 6, 5],
            &[0, 5, 8, 10, 4],
            &[4, 10, 9, 3],
            &[10, 8, 7, 9],
            &[3, 9, 7, 2],
            &[1, 2, 7, 6],
        ],
        Some((7, 2e-4)),
        &[(7, 6, p), (7, 8, p), (7, 9, q), (7, 2, q)],
    );
    (built, one_corner)
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

#[test]
fn a_part_less_itself_with_a_short_edge_inside_its_corners_accuracy_is_empty() {
    let (built, one_corner) = parts();
    assert_eq!(counts(&built), [8, 18, 12]);
    assert_eq!(counts(&one_corner), [8, 17, 11]);
    for (name, a, b) in [
        ("one corner less built", &one_corner, &built),
        ("built less one corner", &built, &one_corner),
    ] {
        // Unsqueezed, the Boolean meets the corner with both ends of the short edge.
        let refused = cx_run(|cx| boolean(a, b, BooleanOp::Subtract, cx)).unwrap_err();
        assert!(
            matches!(
                refused,
                BooleanError::Refused(BooleanRefusal::ChainCutTwice { .. })
            ),
            "{name}: {refused:?}"
        );
        // As the pin's ops: the second operand against the first, then the first against it.
        let done = cx_run(|cx| {
            let b = squeezed_into(b, a, cx).unwrap().body;
            let a = squeezed_into(a, &b, cx).unwrap().body;
            boolean(&a, &b, BooleanOp::Subtract, cx)
        })
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(
            done.body.faces().len(),
            0,
            "{name}: {:?}",
            counts(&done.body)
        );
    }
}

#[test]
fn the_built_part_squeezed_is_the_one_corner_part() {
    let (built, one_corner) = parts();
    let done = cx_run(|cx| squeezed_into(&built, &one_corner, cx)).unwrap();
    let s = &done.body;
    assert_eq!(counts(s), [8, 17, 11]);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let findings = scx_check::check(s, &mut cx, scx_check::Scope::Import).unwrap();
    assert!(
        findings.is_clean(),
        "{:?} {:?}",
        findings.list,
        findings.undecided
    );
    // The one vertex with a wider accuracy: at the middle of p and q, within half of |p q| (7.5e-5) and
    // its rounding of each, and never wider than the corner's 2e-4.
    let widened: Vec<_> = s
        .vertices()
        .filter_map(|v| v.accuracy().map(|r| (v.point(), r.acc.length().mm())))
        .collect();
    assert_eq!(widened.len(), 1, "{widened:?}");
    let (at, acc) = widened[0];
    assert!((7.4e-5..7.6e-5).contains(&acc), "{acc}");
    assert!(at.distance(Point3::new(10.0, 9.0, 10.0)) < 1e-3, "{at:?}");
    // The one-corner part has no edge in a vertex of the built part's: it comes back as it
    // was, with no change.
    let same = cx_run(|cx| squeezed_into(&one_corner, &built, cx)).unwrap();
    assert_eq!(counts(&same.body), counts(&one_corner));
    assert!(same.changes.is_empty());
}

/// #652: the runs of crossings at the two squeezed corners, none of the corner that stays, are read
/// on the budget. A budget that ends there names the one squeeze with the work spent before it, as
/// one that ends in the squeeze itself does.
#[test]
fn a_squeeze_that_ends_in_its_merge_names_the_work_before_it() {
    const RUNS: u32 = 1000;
    let (built, one_corner) = parts();
    let squeezed = |b: &Brep, grant: u64| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(grant));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        squeezed_into(b, &one_corner, &mut cx).map(|d| d.report.work)
    };
    let plain = squeezed(&built, u64::MAX).unwrap();
    let run = |i: u32| {
        let wall = |x: f64, r: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_surface::Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let walls = [wall(0.0, 5.0), wall(f64::from(i), 4.0)];
        let aside = Point3::new(1.0, 2.0, 3.0);
        scx_brep::CrossingRun::new(aside, walls, Length::from_mm(1e-4)).unwrap()
    };
    let corner = Point3::new(10.0, 9.0, 10.0);
    let near = |v: &scx_brep::Vertex<'_>| v.point().distance(corner) < 1e-3;
    let at: Vec<VertexId> = built
        .vertices()
        .filter(near)
        .map(scx_brep::Vertex::id)
        .collect();
    assert_eq!(at.len(), 2);
    let mut d = built.edit();
    for v in at {
        d.vertex_mut(v)
            .unwrap()
            .set_crossing_runs((1..=RUNS).map(run).collect());
    }
    let long = d.finish(&Document::default()).unwrap().0;
    let all = squeezed(&long, u64::MAX).unwrap();
    assert_eq!(all, plain + u64::from(RUNS));
    let before = |b: &Brep, grant: u64| match squeezed(b, grant) {
        Err(RepairError::Exhausted { item: 0, work }) => work,
        other => panic!("{grant}: {other:?}"),
    };
    let begun = before(&built, plain - 1);
    assert!(0 < begun && begun < plain - 1);
    assert_eq!(before(&built, begun), begun);
    assert_eq!(squeezed(&long, all), Ok(all));
    for grant in [begun, plain - 1, all - 2, all - 1] {
        assert_eq!(before(&long, grant), begun, "{grant}");
    }
}

#[test]
fn ordinary_operands_come_back_unchanged() {
    // Two blocks meeting at a face and an edge: no edge of either lies in a vertex of the
    // other at the resolution.
    let doc = Document::default();
    let frame = |o: [f64; 3]| {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let size = [Length::from_mm(10.0); 3];
    let a = scx_testkit::bodies::made::block(&frame([0.0; 3]), size, &doc)
        .unwrap()
        .body;
    let b = scx_testkit::bodies::made::block(&frame([10.0, 5.0, 0.0]), size, &doc)
        .unwrap()
        .body;
    for (x, y) in [(&a, &b), (&b, &a)] {
        let done = cx_run(|cx| squeezed_into(x, y, cx)).unwrap();
        assert_eq!(counts(&done.body), counts(x));
        assert!(done.changes.is_empty());
    }
}
