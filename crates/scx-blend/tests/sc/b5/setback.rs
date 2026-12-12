// Written for solidcorex. Apache-2.0.
//! SolidCraft's setback corner tests (`crates/kernel-solidcore/src/fillet_setback_tests.rs` at
//! 3ca17ff6e4): a box's three edges at one corner rounded, the corner set back along each edge
//! ([`BlendOptions::setbacks`]) and filled.

use core::f64::consts::PI;

use scx_blend::{BlendOptions, FillError, InsertError, SetBack};
use scx_brep::op::{NotHonoured, WarningKind};
use scx_brep::{Brep, Entity, VertexId};
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;

use super::no_findings;
use super::{block, edges_at, full_clean, mm, p3, round_ask, vol, with_cx};

/// The vertex of `b` at `p`.
fn vertex_at(b: &Brep, p: Point3) -> VertexId {
    b.vertices()
        .find(|v| (v.point() - p).length() < 1e-9)
        .map_or_else(|| panic!("no vertex at {p:?}"), scx_brep::Vertex::id)
}

/// The edges at `picks` rounded `r`, each set back `s` from the vertex at `corner`
/// (SolidCraft's `fillet_setback(body, picks, r, &[(corner, s)])`).
fn fillet_setback(
    b: &Brep,
    picks: &[Point3],
    r: f64,
    corner: Point3,
    s: f64,
) -> Result<Brep, InsertError> {
    let edges = edges_at(b, picks);
    let v = vertex_at(b, corner);
    let opts = BlendOptions {
        setbacks: edges
            .iter()
            .map(|&edge| SetBack {
                edge,
                vertex: Some(v),
                distance: mm(s),
            })
            .collect(),
        ..BlendOptions::default()
    };
    with_cx(|cx| scx_blend::blend_with(b, &[round_ask(edges, r)], &opts, cx)).map(|m| m.done.body)
}

/// The 60 × 40 × 20 box.
fn box_60() -> Brep {
    block([0.0, 0.0, 0.0], [60.0, 40.0, 20.0])
}

/// The three edges at (60, 40, 20).
fn corner_edges() -> [Point3; 3] {
    [
        p3(30.0, 40.0, 20.0),
        p3(60.0, 20.0, 20.0),
        p3(60.0, 40.0, 10.0),
    ]
}

/// `fillet_setback_tests.rs::a_corner_set_back_8_blends_through_a_larger_patch`. Set back 8
/// along each edge: outside the corner cube [52, 60] × [32, 40] × [12, 20] the body is the
/// sphere corner's, and inside it the convex body holds the hull of its points on the cube's
/// faces (299.0201) and lies within the three rounds' prisms
/// (512 − 225 (1 − π/4) − 125 (√2 − 1)); the pin's `corner_setback` test. The box stays the box.
/// (SolidCraft's 15 faces, 36 edges and 23 vertices are SMLib's two quadrilaterals per side;
/// scx's fill is its own, and its counts are read, not held.)
#[test]
fn a_corner_set_back_8_blends_through_a_larger_patch() {
    let b = box_60();
    let sphere =
        with_cx(|cx| scx_blend::blend(&b, &[round_ask(edges_at(&b, &corner_edges()), 5.0)], cx))
            .unwrap()
            .done
            .body;
    full_clean(&sphere, "sphere corner");
    let out = fillet_setback(&b, &corner_edges(), 5.0, p3(60.0, 40.0, 20.0), 8.0)
        .unwrap_or_else(|e| panic!("set back 8: {e:?}"));
    full_clean(&out, "set back 8");
    let in_c_sphere = 512.0 - 225.0 * (1.0 - PI / 4.0) - 125.0 * (1.0 - PI / 6.0);
    let prisms = 512.0 - 225.0 * (1.0 - PI / 4.0) - 125.0 * (2f64.sqrt() - 1.0);
    let outside = vol(&sphere) - in_c_sphere;
    let v = vol(&out);
    assert!(
        v > outside + 299.0201 && v < outside + prisms,
        "{v} not in [{}, {}]",
        outside + 299.0201,
        outside + prisms
    );
    // The box stays the box: every vertex within it, and its far corners kept.
    for v in out.vertices() {
        let q = v.point();
        assert!(
            [q.x, q.y, q.z]
                .iter()
                .zip([60.0, 40.0, 20.0])
                .all(|(c, hi)| *c > -1e-9 && *c < hi + 1e-9),
            "{q:?}"
        );
    }
    assert!(out.vertices().any(|v| v.point().to_vec().length() < 1e-9));
}

/// `fillet_setback_tests.rs::a_setback_off_the_rounded_corner_is_refused`, its corner where no
/// edge is rounded: the setbacks name the box's far corner (0, 0, 0), an end of none of the
/// rounded edges. SolidCraft (and the pin) refuse it; no geometry honours it, so scx builds the
/// rounds and names each setback by a `PickNotHonoured` warning on its edge (PF3034, the 12-12
/// pick-warnings ruling, PF3114), never a silent drop. The body is the corner without the
/// setbacks: the same volume, Full clean. (SolidCraft's setback point at no vertex is its
/// pick's: scx's setback names a vertex.)
#[test]
fn a_setback_off_the_rounded_corner_builds_the_rounds_and_names_each_setback() {
    let b = box_60();
    let edges = edges_at(&b, &corner_edges());
    let far = vertex_at(&b, p3(0.0, 0.0, 0.0));
    let opts = BlendOptions {
        setbacks: edges
            .iter()
            .map(|&edge| SetBack {
                edge,
                vertex: Some(far),
                distance: mm(8.0),
            })
            .collect(),
        ..BlendOptions::default()
    };
    let out = with_cx(|cx| scx_blend::blend_with(&b, &[round_ask(edges.clone(), 5.0)], &opts, cx))
        .unwrap_or_else(|e| panic!("setbacks off the corner: {e:?}"))
        .done;
    let named: Vec<Entity> = out
        .report
        .warnings
        .iter()
        .filter(|w| {
            w.kind
                == WarningKind::PickNotHonoured {
                    why: NotHonoured::SetbackOffItsEdge { vertex: far },
                }
        })
        .map(|w| w.entity)
        .collect();
    let mut want: Vec<Entity> = edges.iter().map(|&e| Entity::Edge(e)).collect();
    want.sort();
    assert_eq!(named, want, "{:?}", out.report.warnings);
    let plain = with_cx(|cx| scx_blend::blend(&b, &[round_ask(edges, 5.0)], cx))
        .unwrap()
        .done;
    assert!(
        !plain
            .report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. })),
        "no setback asked, none named"
    );
    let (v, w) = (vol(&out.body), vol(&plain.body));
    assert!((v - w).abs() <= 1e-9 * w, "{v} vs {w} without the setbacks");
    full_clean(&out.body, "setbacks off the corner");
}

/// A setback off its edge beside one that is honoured: the honoured one sets its corner back
/// as alone, the other is named (PF3114). The 60 x 40 x 20 box's corner (60, 40, 20) set back
/// 8 along its three edges, plus a fourth setback on one of them at the far corner.
#[test]
fn a_setback_off_its_edge_leaves_the_honoured_ones_as_they_build() {
    let b = box_60();
    let edges = edges_at(&b, &corner_edges());
    let (near, far) = (
        vertex_at(&b, p3(60.0, 40.0, 20.0)),
        vertex_at(&b, p3(0.0, 0.0, 0.0)),
    );
    let set = |vertex| -> Vec<SetBack> {
        edges
            .iter()
            .map(|&edge| SetBack {
                edge,
                vertex: Some(vertex),
                distance: mm(8.0),
            })
            .collect()
    };
    let run = |setbacks: Vec<SetBack>| {
        let opts = BlendOptions {
            setbacks,
            ..BlendOptions::default()
        };
        with_cx(|cx| scx_blend::blend_with(&b, &[round_ask(edges.clone(), 5.0)], &opts, cx))
            .unwrap()
            .done
    };
    let honoured = run(set(near));
    let mut both = set(near);
    both.push(SetBack {
        edge: edges[0],
        vertex: Some(far),
        distance: mm(8.0),
    });
    let out = run(both);
    let named: Vec<Entity> = out
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
        .map(|w| w.entity)
        .collect();
    assert_eq!(named, [Entity::Edge(edges[0])]);
    let (v, w) = (vol(&out.body), vol(&honoured.body));
    assert!(
        (v - w).abs() <= 1e-9 * w,
        "{v} vs {w} with the honoured setbacks alone"
    );
    assert_eq!(out.body.faces().count(), honoured.body.faces().count());
}

/// The same SolidCraft test, its setback as long as an edge there (the 20 mm upright): refused.
#[test]
fn a_setback_as_long_as_an_edge_is_refused() {
    let b = box_60();
    let r = fillet_setback(&b, &corner_edges(), 5.0, p3(60.0, 40.0, 20.0), 20.0);
    let e = r.expect_err("a setback as long as an edge built");
    assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}");
}

/// `fillet_setback_tests.rs::a_setback_too_short_for_the_fill_is_refused_naming_the_one_that_builds`
/// (SolidCraft#13913). The 40 × 30 × 20 box's corner (40, 30, 20), its three edges rounded 3, set
/// back 3.5: refused naming the least setback that builds, 3.5595 (the pin's); that one builds a solid with no
/// finding (its corner's seams are left undecided by the full check: PF3033).
#[test]
fn a_setback_too_short_for_the_fill_is_refused_naming_the_one_that_builds() {
    let (b, picks, corner) = box_40();
    let r = fillet_setback(&b, &picks, 3.0, corner, 3.5);
    // Refused naming the scale of the setbacks from which the fill certifies: 1.017, so
    // 3.5595.
    match r {
        Err(InsertError::Fill {
            cause: FillError::SetbackTooShort {
                builds: Some(k), ..
            },
            ..
        }) => assert!((3.5 * k - 3.5595).abs() < 1e-9, "names {k}"),
        other => panic!("set back 3.5: {other:?}"),
    }
    let out = fillet_setback(&b, &picks, 3.0, corner, 3.5595).unwrap();
    no_findings(&out, "set back 3.5595", "PF3033");
}

/// PF3033: the corner set back 3.5595 checks clean in full.
#[test]
#[ignore = "PF3033: Full check leaves the 3.5595 setback corner's seams undecided (SsiRefused)"]
fn a_corner_set_back_at_the_least_that_builds_checks_clean() {
    let (b, picks, corner) = box_40();
    full_clean(
        &fillet_setback(&b, &picks, 3.0, corner, 3.5595).unwrap(),
        "set back 3.5595",
    );
}

/// The 40 × 30 × 20 box, its three edges at (40, 30, 20) and that corner.
fn box_40() -> (Brep, [Point3; 3], Point3) {
    (
        block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]),
        [
            p3(20.0, 30.0, 20.0),
            p3(40.0, 15.0, 20.0),
            p3(40.0, 30.0, 10.0),
        ],
        p3(40.0, 30.0, 20.0),
    )
}

/// The warnings of `done` that name a pick not honoured, as (entity, why).
fn not_honoured(done: &scx_blend::Blended) -> Vec<(Entity, NotHonoured)> {
    done.done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::PickNotHonoured { why } => Some((w.entity, why)),
            _ => None,
        })
        .collect()
}

/// The pin's `arguments_are_checked_before_the_kernel` setback (PF1372): the box's edge along x
/// at (30, 40, 20) alone rounded 5 (or chamfered 1), set back 8 at its end (60, 40, 20), where
/// the round only ends. No corner is set back there, so no geometry honours the setback: the
/// pin refuses the blend; scx builds it as if the setback were not asked and names the
/// setback (row PF3126, the 12-12 pick-warnings ruling; docs/12
/// `setback-at-round-end-refused`). The same volume as the blend without it, Full clean.
#[test]
fn a_setback_where_its_round_only_ends_builds_the_round_and_names_it() {
    let b = box_60();
    let edge = edges_at(&b, &[p3(30.0, 40.0, 20.0)]);
    let end = vertex_at(&b, p3(60.0, 40.0, 20.0));
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: edge[0],
            vertex: Some(end),
            distance: mm(8.0),
        }],
        ..BlendOptions::default()
    };
    for (ask, what) in [
        (round_ask(edge.clone(), 5.0), "round"),
        (super::chamfer_ask(edge.clone(), 1.0), "chamfer"),
    ] {
        let asks = [ask];
        let out = with_cx(|cx| scx_blend::blend_with(&b, &asks, &opts, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(
            not_honoured(&out),
            [(
                Entity::Edge(edge[0]),
                NotHonoured::SetbackAtRoundEnd { vertex: end }
            )],
            "{what}"
        );
        let plain = with_cx(|cx| scx_blend::blend(&b, &asks, cx)).unwrap();
        assert!(not_honoured(&plain).is_empty(), "{what}");
        let (v, w) = (vol(&out.done.body), vol(&plain.done.body));
        assert!((v - w).abs() <= 1e-9 * w, "{what}: {v} vs {w}");
        full_clean(&out.done.body, what);
    }
}

/// A setback along an edge no ask blends (row PF3127): the box's edge along x at
/// (30, 40, 20) rounded 5, a setback of 8 asked along the sharp edge along z at
/// (60, 40, 10), at their shared vertex (60, 40, 20), where the round only ends. No corner
/// reads it: the round is built as without it and the setback named. Its edge or vertex not
/// in the body is the caller's to fix: refused by name.
#[test]
fn a_setback_on_an_edge_no_ask_blends_is_named() {
    let b = box_60();
    let [x, z] = [p3(30.0, 40.0, 20.0), p3(60.0, 40.0, 10.0)].map(|q| super::edge_at(&b, q));
    let corner = vertex_at(&b, p3(60.0, 40.0, 20.0));
    let asks = [round_ask(vec![x], 5.0)];
    let plain = with_cx(|cx| scx_blend::blend(&b, &asks, cx)).unwrap();
    for vertex in [Some(corner), None] {
        let opts = BlendOptions {
            setbacks: vec![SetBack {
                edge: z,
                vertex,
                distance: mm(8.0),
            }],
            ..BlendOptions::default()
        };
        let out = with_cx(|cx| scx_blend::blend_with(&b, &asks, &opts, cx))
            .unwrap_or_else(|e| panic!("{vertex:?}: {e:?}"));
        assert_eq!(
            not_honoured(&out),
            [(
                Entity::Edge(z),
                NotHonoured::SetbackOnEdgeNotBlended { vertex }
            )]
        );
        let (v, w) = (vol(&out.done.body), vol(&plain.done.body));
        assert!((v - w).abs() <= 1e-9 * w, "{vertex:?}: {v} vs {w}");
        full_clean(&out.done.body, "setback on the sharp edge");
    }
    // ids not in the body: the round's own new edge and vertex
    let new_edge = plain
        .done
        .body
        .edges()
        .map(scx_brep::Edge::id)
        .find(|&e| b.edge(e).is_none())
        .unwrap();
    let new_vertex = plain
        .done
        .body
        .vertices()
        .map(scx_brep::Vertex::id)
        .find(|&v| b.vertex(v).is_none())
        .unwrap();
    for s in [
        SetBack {
            edge: new_edge,
            vertex: None,
            distance: mm(8.0),
        },
        SetBack {
            edge: x,
            vertex: Some(new_vertex),
            distance: mm(8.0),
        },
    ] {
        let opts = BlendOptions {
            setbacks: vec![s],
            ..BlendOptions::default()
        };
        let e = with_cx(|cx| scx_blend::blend_with(&b, &asks, &opts, cx)).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}");
    }
}

/// An edge picked twice in one request is one pick (07 §12 rule 5, row PF3132; the pin
/// refuses the repeat): the box's three edges at (60, 40, 20) rounded 5 with one picked
/// again, in the same ask or in a second ask of the same size, build as picked once, with
/// no warning. Picked at two sizes it is two requests for one edge, still refused
/// (`PlanError::Twice`).
#[test]
fn an_edge_picked_twice_is_one_pick() {
    let b = box_60();
    let edges = edges_at(&b, &corner_edges());
    let once = with_cx(|cx| scx_blend::blend(&b, &[round_ask(edges.clone(), 5.0)], cx)).unwrap();
    let mut again = edges.clone();
    again.push(edges[1]);
    for asks in [
        vec![round_ask(again, 5.0)],
        vec![
            round_ask(edges.clone(), 5.0),
            round_ask(vec![edges[1]], 5.0),
        ],
    ] {
        let out = with_cx(|cx| scx_blend::blend(&b, &asks, cx)).unwrap();
        assert_eq!(out.done.report.warnings, once.done.report.warnings);
        assert_eq!(vol(&out.done.body), vol(&once.done.body));
        assert_eq!(
            out.done.body.faces().count(),
            once.done.body.faces().count()
        );
        full_clean(&out.done.body, "picked twice");
    }
    let e = with_cx(|cx| {
        scx_blend::blend(
            &b,
            &[
                round_ask(edges.clone(), 5.0),
                round_ask(vec![edges[1]], 4.0),
            ],
            cx,
        )
    })
    .unwrap_err();
    assert!(
        matches!(e, InsertError::Plan(scx_blend::PlanError::Twice { edge }) if edge == edges[1]),
        "{e:?}"
    );
}

/// The 60 × 40 × 20 box with its top back edge along x (y = 40, z = 20) split at x = 20:
/// the body, that edge's two pieces from x = 0 and its vertices at x = 0, 20 and 60.
fn box_60_split() -> (Brep, [scx_brep::EdgeId; 2], [VertexId; 3]) {
    let b = box_60();
    let e = super::edge_at(&b, p3(30.0, 40.0, 20.0));
    let scx_brep::EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape().clone() else {
        panic!("no curve");
    };
    let [a, c] = [interval.min(), interval.max()].map(|t| curve.point(t).x);
    let t = interval.min() + (20.0 - a) / (c - a) * interval.length();
    let mut draft = b.into_draft();
    draft.split_edge(e, t).unwrap();
    let (s, _) = draft.finish(&scx_brep::Document::default()).unwrap();
    let pieces = [p3(10.0, 40.0, 20.0), p3(40.0, 40.0, 20.0)].map(|q| super::edge_at(&s, q));
    let ends = [0.0, 20.0, 60.0].map(|x| vertex_at(&s, p3(x, 40.0, 20.0)));
    (s, pieces, ends)
}

/// A round of `from`'s radius law 2 -> 4 (a cross-section law) along `edges`.
fn law_ask(edges: Vec<scx_brep::EdgeId>, from: VertexId) -> scx_blend::BlendAsk {
    use scx_surface::blend::{LawRound, Measure, Section};
    let law = scx_blend::EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[mm(2.0), mm(4.0)],
        from,
    )
    .unwrap();
    scx_blend::BlendAsk {
        edges,
        size: scx_blend::Size::law(law),
        section: Section::Circle,
    }
}

/// Two equal radius laws are one request only over the same edges (row PF3132, review of
/// pick-warn-2): a law is read along its own ask's chain from its `from`, so the law 2 -> 4
/// from (60, 40, 20) over both pieces of the split edge and the same law over the far piece
/// alone ask two radii of that piece. Still refused as an edge asked twice, never one of
/// them left out (the first alone has volume 47879.82, the second 47919.88). The same law
/// over the same pieces, in either order, is one pick.
#[test]
fn equal_laws_over_different_edges_are_two_requests() {
    let (b, [e1, e2], [_, _, far]) = box_60_split();
    let e = with_cx(|cx| {
        scx_blend::blend(
            &b,
            &[law_ask(vec![e1, e2], far), law_ask(vec![e2], far)],
            cx,
        )
    })
    .unwrap_err();
    assert!(
        matches!(e, InsertError::Plan(scx_blend::PlanError::Twice { edge }) if edge == e2),
        "{e:?}"
    );
    let once = with_cx(|cx| scx_blend::blend(&b, &[law_ask(vec![e1, e2], far)], cx)).unwrap();
    let twice = with_cx(|cx| {
        scx_blend::blend(
            &b,
            &[law_ask(vec![e1, e2], far), law_ask(vec![e2, e1], far)],
            cx,
        )
    })
    .unwrap();
    assert_eq!(vol(&twice.done.body), vol(&once.done.body));
    assert_eq!(twice.done.report.warnings, once.done.report.warnings);
    full_clean(&twice.done.body, "law picked twice");
}

/// An ask left out whole as a repeat does not renumber the rest (row PF3132, review of
/// pick-warn-2): `MadeFace::ask` and a refusal's ask are indices into the asks given. Asks
/// [R5 x, R5 x, R3 y]: y's faces answer ask 2; [R5 x, R5 x, no edges]: the empty ask is ask
/// 2.
#[test]
fn an_ask_left_out_keeps_the_callers_indices() {
    let b = box_60();
    let [x, y] = [p3(30.0, 40.0, 20.0), p3(60.0, 20.0, 20.0)].map(|q| super::edge_at(&b, q));
    let asks = [
        round_ask(vec![x], 5.0),
        round_ask(vec![x], 5.0),
        round_ask(vec![y], 3.0),
    ];
    let out = with_cx(|cx| scx_blend::blend(&b, &asks, cx)).unwrap();
    let asked: Vec<(scx_brep::EdgeId, usize)> =
        out.made.iter().map(|m| (m.edge(), m.ask())).collect();
    assert!(
        asked.contains(&(x, 0)) && asked.contains(&(y, 2)),
        "{asked:?}"
    );
    assert!(
        asked
            .iter()
            .all(|&(e, a)| (e == x && a == 0) || (e == y && a == 2)),
        "{asked:?}"
    );
    let e = with_cx(|cx| {
        scx_blend::blend(
            &b,
            &[
                round_ask(vec![x], 5.0),
                round_ask(vec![x], 5.0),
                round_ask(vec![], 3.0),
            ],
            cx,
        )
    })
    .unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::Plan(scx_blend::PlanError::NoEdges { ask: 2 })
        ),
        "{e:?}"
    );
}

/// A law along a chain of two edges is planned on its edges as the blend cuts them (review
/// of pick-warn-2, rows PF3126, PF3127): the law 2 -> 4 from (60, 40, 20) over both pieces
/// of the split edge, with a setback at the round's end (0, 40, 20) on the near piece, or
/// along the unblended z edge at (60, 40, 20), builds the round as without it and names
/// the setback (before: refused `ViaSetback`, or built with the setback dropped unnamed).
#[test]
fn a_setback_against_a_law_along_a_chain_is_named() {
    let (b, [e1, e2], [near, _, far]) = box_60_split();
    let z = super::edge_at(&b, p3(60.0, 40.0, 10.0));
    let asks = [law_ask(vec![e1, e2], far)];
    let plain = with_cx(|cx| scx_blend::blend(&b, &asks, cx)).unwrap();
    for (setback, why) in [
        (
            SetBack {
                edge: e1,
                vertex: Some(near),
                distance: mm(6.0),
            },
            NotHonoured::SetbackAtRoundEnd { vertex: near },
        ),
        (
            SetBack {
                edge: z,
                vertex: Some(far),
                distance: mm(6.0),
            },
            NotHonoured::SetbackOnEdgeNotBlended { vertex: Some(far) },
        ),
    ] {
        let opts = BlendOptions {
            setbacks: vec![setback],
            ..BlendOptions::default()
        };
        let out = with_cx(|cx| scx_blend::blend_with(&b, &asks, &opts, cx))
            .unwrap_or_else(|e| panic!("{why:?}: {e:?}"));
        assert_eq!(not_honoured(&out), [(Entity::Edge(setback.edge), why)]);
        let (v, w) = (vol(&out.done.body), vol(&plain.done.body));
        assert!((v - w).abs() <= 1e-9 * w, "{why:?}: {v} vs {w}");
        full_clean(&out.done.body, "setback against a chain law");
    }
}

/// A setback naming no vertex is asked at both ends of its edge (pickwarn-review-2, row
/// PF3126). The box's edge along x at (30, 40, 20) rounded 5 alone, set back 8 with no
/// vertex: its round only ends at both (0, 40, 20) and (60, 40, 20), so no geometry honours it
/// and each end is named (before: built as the plain round, unnamed). With the three edges at
/// (60, 40, 20) rounded and set back there, the same no-vertex setback on x is honoured at
/// that corner and named only at x's other end, where its round only ends: the body is the
/// corner set back with x's setback naming (60, 40, 20).
#[test]
fn a_setback_naming_no_vertex_is_named_at_each_end_its_round_only_ends() {
    let b = box_60();
    let corner = vertex_at(&b, p3(60.0, 40.0, 20.0));
    let far = vertex_at(&b, p3(0.0, 40.0, 20.0));
    let edges = edges_at(&b, &corner_edges());
    let x = edges[0];
    let at = |edge, vertex| SetBack {
        edge,
        vertex,
        distance: mm(8.0),
    };
    let opts = |setbacks| BlendOptions {
        setbacks,
        ..BlendOptions::default()
    };
    // x alone: both ends named, the plain round built
    let asks = [round_ask(vec![x], 5.0)];
    let out = with_cx(|cx| scx_blend::blend_with(&b, &asks, &opts(vec![at(x, None)]), cx))
        .unwrap_or_else(|e| panic!("x alone: {e:?}"));
    let mut named = not_honoured(&out);
    named.sort_by_key(|(_, why)| match why {
        NotHonoured::SetbackAtRoundEnd { vertex } => Some(*vertex),
        _ => None,
    });
    let mut want = [
        (
            Entity::Edge(x),
            NotHonoured::SetbackAtRoundEnd { vertex: corner },
        ),
        (
            Entity::Edge(x),
            NotHonoured::SetbackAtRoundEnd { vertex: far },
        ),
    ];
    want.sort_by_key(|(_, why)| match why {
        NotHonoured::SetbackAtRoundEnd { vertex } => Some(*vertex),
        _ => None,
    });
    assert_eq!(named, want);
    let plain = with_cx(|cx| scx_blend::blend(&b, &asks, cx)).unwrap();
    let (v, w) = (vol(&out.done.body), vol(&plain.done.body));
    assert!((v - w).abs() <= 1e-9 * w, "x alone: {v} vs {w}");
    full_clean(&out.done.body, "x alone");
    // the three rounded: x's setback honoured at the corner, named at its far end only
    let asks = [round_ask(edges.clone(), 5.0)];
    let with = |x_at| {
        let mut s = vec![at(x, x_at)];
        s.extend(edges[1..].iter().map(|&e| at(e, Some(corner))));
        with_cx(|cx| scx_blend::blend_with(&b, &asks, &opts(s), cx))
            .unwrap_or_else(|e| panic!("three, x at {x_at:?}: {e:?}"))
    };
    let out = with(None);
    assert_eq!(
        not_honoured(&out),
        [(
            Entity::Edge(x),
            NotHonoured::SetbackAtRoundEnd { vertex: far }
        )]
    );
    let named_corner = with(Some(corner));
    assert!(not_honoured(&named_corner).is_empty());
    let (v, w) = (vol(&out.done.body), vol(&named_corner.done.body));
    assert!((v - w).abs() <= 1e-9 * w, "three: {v} vs {w}");
    full_clean(&out.done.body, "three");
}

/// A crossing found after an ask is left out names the caller's ask (pickwarn-review-2 FIX 1,
/// row PF3132): the thin-walled box of `hollow.rs`, its bottom outer edge at (0, -32, 0)
/// rounded 1 asked twice, then its top edge at (0, 32, 42) rounded 7, which breaks through
/// the 2 mm wall. The second R1 is one pick with the first and is left out; the breaking
/// round still names ask 2, as the caller numbered it (before: ask 1).
#[test]
fn a_crossing_after_an_ask_left_out_names_the_callers_ask() {
    let b = super::cut(
        &block([-52.0, -32.0, 0.0], [52.0, 32.0, 42.0]),
        &block([-50.0, -30.0, -1.0], [50.0, 30.0, 40.0]),
    );
    let [bottom, top] = [p3(0.0, -32.0, 0.0), p3(0.0, 32.0, 42.0)].map(|q| super::edge_at(&b, q));
    let asks = [
        round_ask(vec![bottom], 1.0),
        round_ask(vec![bottom], 1.0),
        round_ask(vec![top], 7.0),
    ];
    let e = with_cx(|cx| scx_blend::blend(&b, &asks, cx)).unwrap_err();
    let InsertError::BreaksThrough(t) = &e else {
        panic!("{e:?}")
    };
    assert_eq!(
        t.by(),
        scx_blend::Breaker::Round { edge: top, ask: 2 },
        "{e:?}"
    );
}
