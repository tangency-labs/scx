// Written for solidcorex. Apache-2.0.
//! Whether two rounds close on the vertex they share or run on over it (row PF7170), told by the
//! faces there and not by how long the edges are or where they are split.
//!
//! The bodies are of nets stitched together, in mm. The first is a block with a valley along x:
//! its floor is `z = 0` over `y <= 0`, and over `y >= 0` its top is `z = y m(x)`,
//! `m(x) = m0 + M x^2 / (3 + x^2)`, each half a rational cubic net. At `x = 0` the walls open by
//! the angle whose tangent is `m0`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::{BlendAsk, Closing, CornerKind, EndKind, Plan, PlanError, closes_at, plan_under};
use crate::{Size, TraceError};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{Want, stitch};
use scx_surface::blend::Section;

type P = [f64; 3];
/// A Bezier curve's points and weights.
type Row = Vec<(P, f64)>;

fn bezier(d: usize) -> KnotVector {
    let mut k = vec![0.0; d + 1];
    k.extend(vec![1.0; d + 1]);
    KnotVector::new(d, k).unwrap()
}

/// The net of the rows `rows` along v, each a curve along u; its v degree one less than their
/// count.
fn net(rows: &[Row]) -> NurbsSurface<3> {
    let n = rows[0].len();
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..n {
        for row in rows {
            points.push(row[i].0);
            weights.push(row[i].1);
        }
    }
    let shape = |v| Net::new(n, rows.len(), v).unwrap();
    let weights = Net::new(n, rows.len(), weights).unwrap();
    let (u, v) = (bezier(n - 1), bezier(rows.len() - 1));
    NurbsSurface::new(u, v, shape(points), Some(weights)).unwrap()
}

fn line(a: P, b: P) -> Row {
    vec![(a, 1.0), (b, 1.0)]
}

fn solid(nets: Vec<NurbsSurface<3>>) -> Brep {
    let doc = Document::default();
    let sheets: Vec<Brep> = nets
        .into_iter()
        .map(|n| {
            scx_make::nurbs_sheet(n, None, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        })
        .collect();
    let sheets: Vec<&Brep> = sheets.iter().collect();
    stitch(&sheets, Want::Solid, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
}

const WIDE: f64 = 10.0;

/// `(x, y, y m(x))` over `x` in `[a, b]`, which does not hold nought inside, along x; the curve's
/// parameter runs from `b` to `a` where `back`.
fn ridge([a, b]: [f64; 2], y: f64, [m0, m]: [f64; 2], back: bool) -> Row {
    let mut row: Row = [[a; 3], [a, a, b], [a, b, b], [b; 3]]
        .into_iter()
        .map(|[p, q, r]| {
            let (sum, pairs) = (p + q + r, p * q + q * r + r * p);
            let w = 3.0 + pairs / 3.0;
            (
                [(sum + p * q * r) / w, y, y * (m0 + m * pairs / 3.0 / w)],
                w,
            )
        })
        .collect();
    if back {
        row.reverse();
    }
    row
}

/// The block with the valley, its faces split across x at `cuts`.
fn valley(cuts: &[f64], m: [f64; 2], back: bool) -> Brep {
    let down = |row: &Row| -> Row {
        row.iter()
            .map(|&([x, y, _], w)| ([x, y, -WIDE], w))
            .collect()
    };
    let mut nets = Vec::new();
    for ends in cuts.windows(2) {
        let ends = [ends[0], ends[1]];
        let [out, mid, far] = [-WIDE, 0.0, WIDE].map(|y| {
            let m = if y > 0.0 { m } else { [0.0; 2] };
            ridge(ends, y, m, back)
        });
        for [p, q] in [[&out, &mid], [&mid, &far]] {
            nets.push(net(&[p.clone(), q.clone()]));
            nets.push(net(&[down(p), down(q)]));
        }
        for side in [&out, &far] {
            nets.push(net(&[side.clone(), down(side)]));
        }
    }
    for x in [cuts[0], cuts[cuts.len() - 1]] {
        let top = |y: f64| {
            let rise = m[0] + m[1] * x * x / (3.0 + x * x);
            [x, y, y.max(0.0) * rise]
        };
        for [a, b] in [[-WIDE, 0.0], [0.0, WIDE]] {
            let low = |y: f64| [x, y, -WIDE];
            nets.push(net(&[line(top(a), top(b)), line(low(a), low(b))]));
        }
    }
    solid(nets)
}

fn vertex(body: &Brep, p: P) -> VertexId {
    let p = Point3::new(p[0], p[1], p[2]);
    body.vertices()
        .find(|v| (v.point() - p).length() < 1e-9)
        .unwrap()
        .id()
}

/// The edges along the x axis, by where they lie.
fn along_x(body: &Brep) -> Vec<EdgeId> {
    let mut found: Vec<(f64, EdgeId)> = body
        .edges()
        .filter_map(|e| {
            let ends = e.ends().map(|v| body.vertex(v).unwrap().point());
            // a pole's own edge has no length
            let long = (ends[1] - ends[0]).length() > 1e-9;
            (long && ends.iter().all(|p| p.y.abs() + p.z.abs() < 1e-9))
                .then_some((ends[0].x + ends[1].x, e.id()))
        })
        .collect();
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    found.into_iter().map(|(_, e)| e).collect()
}

fn asks(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }]
}

fn tolerance() -> Length {
    Document::default().resolution().approx()
}

/// What decides at the origin between the two edges that meet there, for a round of 1, asked in
/// either order.
fn at_the_origin(body: &Brep) -> Closing {
    let v = vertex(body, [0.0; 3]);
    let meet: Vec<EdgeId> = along_x(body)
        .into_iter()
        .filter(|&e| body.edge(e).unwrap().ends().contains(&v))
        .collect();
    let &[a, b] = meet.as_slice() else {
        panic!("{meet:?}");
    };
    let tol = tolerance().mm();
    let read = |pair| {
        closes_at(
            body,
            v,
            pair,
            (tol, tol),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let (got, back) = (read([a, b]), read([b, a]));
    match (got, back) {
        // the edge named is the first asked whose end is not read
        (Closing::Unread { .. }, Closing::Unread { .. }) => {}
        _ => assert_eq!(got, back),
    }
    got
}

/// The walls of the valley are tangent at the origin, whatever they do beside it. Read a 1024th of
/// the edge in, 1 mm on an edge of 1024, they stood apart by a sine of 0.0624 with `M` 0.250 and
/// 0.0626 with 0.251, either side of the sixteenth once asked there, and split at 512 the second
/// was under it again (t2 1230A).
#[test]
fn rounds_close_where_the_faces_are_tangent_however_the_edges_are_split() {
    let long: &[f64] = &[-1024.0, 0.0, 1024.0];
    let split: &[f64] = &[-1024.0, -512.0, 0.0, 512.0, 1024.0];
    for (cuts, m, back) in [
        (long, 0.250, false),
        (long, 0.251, false),
        (long, 0.251, true),
        (split, 0.250, false),
        (split, 0.251, false),
        (split, 0.251, true),
        (long, 40.0, false),
    ] {
        let body = valley(cuts, [0.0, m], back);
        let got = at_the_origin(&body);
        assert_eq!(got, Closing::Closes, "{cuts:?} {m} {back}");
    }
}

/// Walls that open by no more than the tolerance over the radius close the round's section to
/// within the tolerance; a little more and it has a width, and the round runs on.
#[test]
fn a_shallow_opening_is_told_by_the_width_of_the_section() {
    let tol = tolerance().mm();
    for (m0, want) in [
        (0.5 * tol, Closing::Closes),
        (0.99 * tol, Closing::Closes),
        (1.01 * tol, Closing::Open),
        (1e-3, Closing::Open),
        (0.05, Closing::Open),
    ] {
        for (cuts, back) in [
            (&[-1024.0, 0.0, 1024.0][..], false),
            (&[-8.0, 0.0, 8.0][..], true),
        ] {
            let body = valley(cuts, [m0, 0.25], back);
            assert_eq!(at_the_origin(&body), want, "{m0} {cuts:?} {back}");
        }
    }
}

fn planned(body: &Brep, edges: Vec<EdgeId>, proofs: Proofs) -> Result<Plan, PlanError> {
    plan_under(
        body,
        &asks(edges),
        tolerance(),
        &mut Budget::unlimited(),
        &Stop::new(),
        proofs.into(),
    )
}

fn kinds_at(plan: &Plan, v: VertexId) -> Vec<CornerKind> {
    let at = plan.corners().iter().filter(|c| c.vertex() == v);
    at.map(super::Corner::kind).collect()
}

/// The plan of all the valley's edges: two chains that vanish at the origin, in both modes and asked
/// in either order; one chain where the valley is open there.
#[test]
fn a_valley_is_planned_as_two_rounds_or_one() {
    let long: &[f64] = &[-1024.0, 0.0, 1024.0];
    let split: &[f64] = &[-1024.0, -512.0, 0.0, 512.0, 1024.0];
    for (cuts, m, back, proofs) in [
        (long, 0.250, false, Proofs::Sample),
        (long, 0.251, false, Proofs::Sample),
        (long, 0.251, true, Proofs::Sample),
        (split, 0.250, false, Proofs::Sample),
        (split, 0.251, false, Proofs::Sample),
        (split, 0.251, true, Proofs::Sample),
        (long, 0.250, false, Proofs::Prove),
        (long, 0.251, false, Proofs::Prove),
        (long, 0.251, true, Proofs::Prove),
    ] {
        let what = format!("{cuts:?} {m} {proofs:?} {back}");
        let body = valley(cuts, [0.0, m], back);
        let mut edges = along_x(&body);
        if back {
            edges.reverse();
        }
        let plan = planned(&body, edges, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(plan.chains().len(), 2, "{what}");
        let at = kinds_at(&plan, vertex(&body, [0.0; 3]));
        assert_eq!(at, [CornerKind::End(EndKind::Vanishes)], "{what}");
    }
    // (Prove does not trace it: `a_split_of_curved_walls_is_not_traced_under_prove`)
    let open = valley(&[-8.0, 0.0, 8.0], [0.05, 0.25], false);
    let plan = planned(&open, along_x(&open), Proofs::Sample).unwrap();
    assert_eq!(plan.chains().len(), 1);
}

/// Where curved walls are split across a round, Prove does not trace it over the split: a knot line
/// each wall's net ends on. That is so far from any tangent point (`x` from 4 to 8, split at 6) as in
/// the split valley, whose origin is decided all the same, and is a gap of the trace.
#[test]
fn a_split_of_curved_walls_is_not_traced_under_prove() {
    let split: &[f64] = &[-1024.0, -512.0, 0.0, 512.0, 1024.0];
    for (cuts, m0) in [(&[4.0, 6.0, 8.0][..], 0.05), (split, 0.0)] {
        let body = valley(cuts, [m0, 0.25], false);
        assert!(planned(&body, along_x(&body), Proofs::Sample).is_ok());
        let got = planned(&body, along_x(&body), Proofs::Prove).map(|p| p.chains().len());
        assert!(
            matches!(
                got,
                Err(PlanError::Trace {
                    cause: TraceError::Rail { .. },
                    ..
                })
            ),
            "{cuts:?}: {got:?}"
        );
    }
}

/// A wedge of 8 by 10 either side of `x = 0`, 10 high, its front the plane `y = 0`. Its top is two
/// triangles with a pole at the middle of the front edge, `S = v ((1 - s) E(0) + s E(1))`, every
/// line of `u` straight from it. `s = u` where not `flat`, and the pole is of the first order. Where
/// `flat`, `s = u^2 + u (1 - u) v^4` from the front edge on: `S_u` is `v^5` times a constant along
/// that edge, so the normal's first term there is of the fifth order. `s` rises with `u` at every
/// `v > 0`, so either way the top is the plane once over.
fn fanned(flat: bool) -> Brep {
    let (right, back, left) = ([8.0, 0.0, 0.0], [0.0, -WIDE, 0.0], [-8.0, 0.0, 0.0]);
    let low = |[x, y, _]: P| [x, y, -WIDE];
    let o = [0.0; 3];
    let mix = |a: P, b: P, t: f64| std::array::from_fn(|k| a[k] + t * (b[k] - a[k]));
    let mut nets = Vec::new();
    for [a, b] in [[right, back], [back, left]] {
        let rows: Vec<Row> = if flat {
            let front = if a == back { b } else { a };
            let row = |j: u32| {
                let t = f64::from(j) / 5.0;
                let middle = if j == 5 {
                    mix(a, b, 0.5)
                } else {
                    mix(o, front, t)
                };
                vec![(mix(o, a, t), 1.0), (middle, 1.0), (mix(o, b, t), 1.0)]
            };
            (0..=5).map(row).collect()
        } else {
            vec![line(o, o), line(a, b)]
        };
        nets.push(net(&rows));
        nets.push(net(&[line(low(o), low(o)), line(low(a), low(b))]));
        nets.push(net(&[line(a, b), line(low(a), low(b))]));
    }
    for end in [right, left] {
        nets.push(net(&[line(o, end), line(low(o), low(end))]));
    }
    solid(nets)
}

/// Each mode names the vertex at the origin and does not decide.
fn undecided(body: &Brep) {
    let got = at_the_origin(body);
    assert!(matches!(got, Closing::Unread { .. }), "{got:?}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        match planned(body, along_x(body), proofs).map(|p| p.chains().len()) {
            Err(PlanError::Read {
                cause: TraceError::ClosingUndecided { vertex: at, .. },
                ..
            }) => assert_eq!(at, vertex(body, [0.0; 3]), "{proofs:?}"),
            got => panic!("{proofs:?}: {got:?}"),
        }
    }
}

/// Walls that open by the tolerance over the radius to the last places: which side of it they are is
/// within the error of their normals, and neither mode decides. A hundredth to either side both do
/// (`a_shallow_opening_is_told_by_the_width_of_the_section`).
#[test]
fn an_opening_at_the_tolerance_is_undecided() {
    let tol = tolerance().mm();
    undecided(&valley(&[-8.0, 0.0, 8.0], [tol, 0.25], false));
}

/// A pole whose partials vanish past the order the limit is read to has no bounded normal, and
/// neither mode decides at a vertex on it, though the faces beside it stand square. At a pole of the
/// first order both do: the rounds run on, and are built.
#[test]
fn a_vertex_whose_normals_are_not_bounded_is_undecided() {
    let plain = fanned(false);
    assert_eq!(at_the_origin(&plain), Closing::Open);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = crate::blend(&plain, &asks(along_x(&plain)), &mut cx);
        assert!(made.is_ok(), "{proofs:?}: {:?}", made.err());
    }
    undecided(&fanned(true));
}
