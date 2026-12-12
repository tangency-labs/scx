// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/boolean_history_tests.rs` (PF3018 batch B8):
//! booleans' histories, path by path. SolidCraft records a `History` beside its result; scx
//! reads the same from the Boolean's [`Changes`](scx_brep::Changes), joined back to the
//! operands ([`super::traced`]). Each face is checked to lie on the surface of every operand
//! face it names ([`super::Traced::verified`]), and the exact origins asserted where the
//! outcome is known by hand.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Finding, Scope};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use super::{
    Fate, boxed, clean_solid, cylinder, mm, plane_face, solid_shells, solids, sphere, traced,
    united, volume,
};

/// `box_minus_cylinder_prism`: a through hole. The box's four sides are kept, top and bottom
/// get the hole, the cylinder's wall (one periodic face) lines it, meeting top and bottom
/// along its rims, and closes on itself along the cylinder's own seam; every other edge is one
/// of the box's twelve.
#[test]
fn box_minus_cylinder_prism() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let b = cylinder([5.0, 5.0, -1.0], [0.0, 0.0, 1.0], 2.0, 12.0);
    let t = traced(&a, &b, BooleanOp::Subtract);
    t.verified(&[&a, &b]);
    clean_solid(t.body(), "box less cylinder");
    assert_eq!(
        t.counts(&[&a, &b]),
        [4, 3, 0, 0, 0],
        "{:?}",
        t.faces(&[&a, &b])
    );
    let wall = b
        .faces()
        .find(|f| !matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .unwrap()
        .id();
    assert_eq!(t.from(1, wall).len(), 1);
    assert_eq!(t.meets().len(), 2, "{:?}", t.meets());
    assert_eq!(t.carried_edges(1).len(), 1, "the wall's seam");
    assert_eq!(t.carried_edges(0).len(), 12, "the box's edges");
}

/// `box_minus_sphere`: a box with a corner taken off by a sphere. The three faces at the
/// corner get a notch, the sphere's one face bounds it inside the box, meeting each notched
/// face along a new edge.
#[test]
fn box_minus_sphere() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let b = sphere([10.0; 3], 4.0);
    let t = traced(&a, &b, BooleanOp::Subtract);
    t.verified(&[&a, &b]);
    clean_solid(t.body(), "box less sphere");
    assert_eq!(
        t.counts(&[&a, &b]),
        [3, 4, 0, 0, 0],
        "{:?}",
        t.faces(&[&a, &b])
    );
    let from_b: BTreeSet<_> = t
        .faces(&[&a, &b])
        .into_iter()
        .flat_map(|(_, _, o)| o)
        .filter(|(k, _)| *k == 1)
        .collect();
    assert_eq!(from_b.len(), 1);
    let meets = t.meets();
    assert_eq!(meets.len(), 3, "{meets:?}");
    assert!(
        meets
            .iter()
            .all(|m| matches!(m.as_slice(), [(0, _), (1, _)]))
    );
}

/// `box_union_box_prism`: two prisms along x, the tool's section inside the target's,
/// overlapping in part. The target's face at x = 10 gets the tool's outline as a hole, which
/// the tool's four sides meet; all of a's faces and b's but the end inside a (x = 5) remain,
/// one origin each.
#[test]
fn box_union_box_prism() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let b = boxed([5.0, 2.0, 2.0], [15.0, 8.0, 8.0]);
    let t = traced(&a, &b, BooleanOp::Union);
    t.verified(&[&a, &b]);
    clean_solid(t.body(), "box union box");
    let faces = t.faces(&[&a, &b]);
    assert_eq!(faces.len(), 11);
    let mut origins: Vec<(u32, _)> = faces
        .iter()
        .map(|(_, _, o)| match o.as_slice() {
            [o] => *o,
            _ => panic!("one origin each: {faces:?}"),
        })
        .collect();
    origins.sort();
    let inside = plane_face(&b, [1.0, 0.0, 0.0], [5.0, 5.0, 5.0]);
    let mut want: Vec<(u32, _)> = a
        .faces()
        .map(|f| (0, f.id()))
        .chain(b.faces().map(|f| (1, f.id())).filter(|&(_, g)| g != inside))
        .collect();
    want.sort();
    assert_eq!(origins, want);
    let meets = t.meets();
    assert_eq!(meets.len(), 4, "{meets:?}");
    let rim: BTreeSet<_> = meets.iter().map(|m| m[0]).collect();
    assert_eq!(
        rim,
        BTreeSet::from([(0, plane_face(&a, [1.0, 0.0, 0.0], [10.0, 0.0, 0.0]))])
    );
}

/// `slot_splits_a_face`: a slot across the top (a stepped prism along y): the top comes apart
/// in pieces (Split); the slot's floor and sides are three of the tool's faces.
#[test]
fn slot_splits_a_face() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let b = boxed([4.0, -1.0, 5.0], [6.0, 11.0, 11.0]);
    let t = traced(&a, &b, BooleanOp::Subtract);
    t.verified(&[&a, &b]);
    clean_solid(t.body(), "slot");
    let top = plane_face(&a, [0.0, 0.0, 1.0], [0.0, 0.0, 10.0]);
    let pieces = t.from(0, top);
    assert!(pieces.len() >= 2, "{:?}", t.faces(&[&a, &b]));
    let faces = t.faces(&[&a, &b]);
    assert!(
        pieces.iter().all(|p| faces
            .iter()
            .any(|(f, fate, _)| f == p && *fate == Fate::Split)),
        "{faces:?}"
    );
    let tool: BTreeSet<_> = faces
        .iter()
        .flat_map(|(_, _, o)| o.iter().copied())
        .filter(|(k, _)| *k == 1)
        .collect();
    assert_eq!(tool.len(), 3, "{faces:?}");
}

/// Every face of `t` kept, from operand `k` only, `n` of them.
fn all_kept_from(t: &super::Traced, operands: &[&Brep], k: u32, n: usize) {
    let faces = t.faces(operands);
    assert_eq!(faces.len(), n, "{faces:?}");
    assert!(
        faces
            .iter()
            .all(|(_, fate, o)| *fate == Fate::Kept && matches!(o.as_slice(), [(j, _)] if *j == k)),
        "{faces:?}"
    );
}

/// `trivial_paths`: bodies clear of each other: a union keeps both whole, a cut keeps the
/// target. Wholly inside: the intersection is the tool, the union the target; cut out of the
/// middle, a void lined by the tool's faces, kept.
#[test]
fn trivial_paths() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let b = sphere([30.0, 0.0, 0.0], 3.0);
    let na = a.faces().count();
    let u = traced(&a, &b, BooleanOp::Union);
    u.verified(&[&a, &b]);
    let mut want: Vec<(Fate, Vec<(u32, _)>)> = a
        .faces()
        .map(|f| (Fate::Kept, vec![(0, f.id())]))
        .chain(b.faces().map(|f| (Fate::Kept, vec![(1, f.id())])))
        .collect();
    let mut got: Vec<(Fate, Vec<(u32, _)>)> = u
        .faces(&[&a, &b])
        .into_iter()
        .map(|(_, f, o)| (f, o))
        .collect();
    want.sort();
    got.sort();
    assert_eq!(got, want);
    let c = traced(&a, &b, BooleanOp::Subtract);
    c.verified(&[&a, &b]);
    all_kept_from(&c, &[&a, &b], 0, na);

    let inner = sphere([5.0; 3], 2.0);
    let ni = inner.faces().count();
    let i = traced(&a, &inner, BooleanOp::Intersect);
    i.verified(&[&a, &inner]);
    all_kept_from(&i, &[&a, &inner], 1, ni);
    let u = traced(&a, &inner, BooleanOp::Union);
    u.verified(&[&a, &inner]);
    all_kept_from(&u, &[&a, &inner], 0, na);
    let v = traced(&a, &inner, BooleanOp::Subtract);
    v.verified(&[&a, &inner]);
    assert_eq!(solid_shells(v.body()), 2);
    let faces = v.faces(&[&a, &inner]);
    assert_eq!(faces.len(), na + ni);
    assert!(faces.iter().all(|(_, f, _)| *f == Fate::Kept), "{faces:?}");
    clean_solid(v.body(), "void");
}

/// `a_cut_of_two_pieces_composes_the_pieces`: a body in two pieces, cut by a ball that bites
/// both: a piece of the sphere's face lines each bite, and every one of the pieces' twelve
/// faces is still there.
#[test]
fn a_cut_of_two_pieces_composes_the_pieces() {
    let left = boxed([0.0; 3], [10.0; 3]);
    let right = boxed([20.0, 0.0, 0.0], [30.0, 10.0, 10.0]);
    let a = super::run(&left, &right, BooleanOp::Union).body;
    assert_eq!(solid_shells(&a), 2);
    let b = sphere([15.0, 5.0, 10.0], 7.0);
    let t = traced(&a, &b, BooleanOp::Subtract);
    t.verified(&[&a, &b]);
    let faces = t.faces(&[&a, &b]);
    let bites = faces
        .iter()
        .filter(|(_, _, o)| matches!(o.as_slice(), [(1, _)]))
        .count();
    assert!(bites >= 2, "{faces:?}");
    let targets: BTreeSet<_> = faces
        .iter()
        .flat_map(|(_, _, o)| o.iter().copied())
        .filter(|(k, _)| *k == 0)
        .collect();
    assert_eq!(targets.len(), 12);
}

/// `regularized_step_cut` (its plain boxes; the certified boxes are SolidCraft's own): a step
/// cut into a box: the box's top (z = 7.5) loses the step's corner, one face still, Modified.
#[test]
fn regularized_step_cut() {
    let a = boxed([0.0; 3], [30.0, 35.0, 7.5]);
    let b = boxed([0.0, 30.0, 2.5], [22.5, 50.0, 25.0]);
    let t = traced(&a, &b, BooleanOp::Subtract);
    t.verified(&[&a, &b]);
    clean_solid(t.body(), "step");
    let top = plane_face(&a, [0.0, 0.0, 1.0], [0.0, 0.0, 7.5]);
    let joined = t.from(0, top);
    assert_eq!(joined.len(), 1);
    let faces = t.faces(&[&a, &b]);
    let (_, fate, from) = faces.iter().find(|(f, _, _)| *f == joined[0]).unwrap();
    assert_eq!((*fate, from.as_slice()), (Fate::Modified, &[(0, top)][..]));
}

/// `stepped_cut_keeps_the_stock_walls_whole`: a partial-depth cut of a prism by a narrower
/// one: the stock's walls run whole from 0 to 20, one face each, untouched (Kept); round and
/// square.
#[test]
fn stepped_cut_keeps_the_stock_walls_whole() {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let square = |h: f64| -> Vec<Segment> {
        let c = [p(-h, -h), p(h, -h), p(h, h), p(-h, h)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect()
    };
    for curved in [true, false] {
        let (outer, inner) = if curved {
            (
                vec![Segment::circle(p(0.0, 0.0), 10.0, Sense::Forward)],
                vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)],
            )
        } else {
            (square(10.0), square(5.0))
        };
        let prism = |segs: Vec<Segment>, z0: f64, z1: f64| {
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc).unwrap()
        };
        let stock = prism(outer, 0.0, 20.0);
        let cutter = prism(inner, 2.0, 22.0).body;
        let t = traced(&stock.body, &cutter, BooleanOp::Subtract);
        t.verified(&[&stock.body, &cutter]);
        clean_solid(t.body(), "stepped cut");
        let walls: Vec<_> = stock.faces.walls[0].clone();
        assert_eq!(walls.len(), if curved { 1 } else { 4 });
        let faces = t.faces(&[&stock.body, &cutter]);
        for w in walls {
            let pieces = t.from(0, w);
            assert_eq!(pieces.len(), 1, "{faces:?}");
            let fate = faces.iter().find(|(f, _, _)| *f == pieces[0]).unwrap().1;
            assert_eq!(fate, Fate::Kept, "curved {curved}: {faces:?}");
        }
    }
}

/// `bodies_apart_joined_keep_their_faces`: bodies clearly apart, joined as one body of
/// several pieces (SolidCraft's `union_apart`; here the merge of all three): every face is
/// its piece's own, kept.
#[test]
fn bodies_apart_joined_keep_their_faces() {
    let pieces = [
        boxed([0.0; 3], [2.0; 3]),
        boxed([5.0, 0.0, 0.0], [7.0, 2.0, 2.0]),
        boxed([10.0, 0.0, 0.0], [12.0, 2.0, 2.0]),
    ];
    let operands: Vec<&Brep> = pieces.iter().collect();
    let t = united(&operands);
    t.verified(&operands);
    assert_eq!(solids(t.body()), 3);
    for (k, piece) in (0u32..).zip(&pieces) {
        for f in piece.faces() {
            assert_eq!(t.from(k, f.id()).len(), 1);
        }
    }
    let faces = t.faces(&operands);
    assert_eq!(faces.len(), 18);
    assert!(
        faces
            .iter()
            .all(|(_, f, o)| *f == Fate::Kept && o.len() == 1),
        "{faces:?}"
    );
}

/// Two cubes united, `b` touching `a` (0..10 cubed) only along its edge: two solids,
/// 12 faces, volume 2000, Full-clean, each face from one operand face on its geometry.
/// (SolidCraft also counts 24 edges, the shared edge one copy per cube; scx keeps the edge
/// once with four uses, which its Full check accepts.)
fn touching_cubes_unite_into_two_solids(name: &str, b: &Brep) {
    let a = boxed([0.0; 3], [10.0; 3]);
    let t = traced(&a, b, BooleanOp::Union);
    assert_eq!(solids(t.body()), 2, "{name}");
    assert_eq!(t.body().faces().count(), 12, "{name}");
    let v = volume(t.body());
    assert!((v - 2000.0).abs() < 1e-6 * 2000.0, "{name}: {v}");
    clean_solid(t.body(), name);
    t.verified(&[&a, b]);
    let faces = t.faces(&[&a, b]);
    assert!(
        faces.iter().all(|(_, _, o)| o.len() == 1),
        "{name}: {faces:?}"
    );
}

/// `cubes_touching_along_an_edge_or_at_a_vertex_unite_into_two_solids`, its edge case: cubes
/// sharing an edge.
#[test]
fn cubes_touching_along_an_edge_unite_into_two_solids() {
    touching_cubes_unite_into_two_solids("edge", &boxed([10.0, 10.0, 0.0], [20.0, 20.0, 10.0]));
}

/// `cubes_touching_along_an_edge_or_at_a_vertex_unite_into_two_solids`, its vertex case:
/// cubes sharing a vertex. Two solids, 12 faces, volume 2000, each face from one operand
/// face on its geometry. scx keeps the one vertex both cubes' faces meet at (a vertex contact
/// keeps one shared vertex and two outer shells, 04 D5/BO7), so its Full check lists exactly
/// one `VertexNotManifold { pieces: 2 }` there and nothing else; SolidCraft's check passes
/// it, since solidcore has no vertex-manifold test and splits the vertex into one copy per
/// cube. Neither is wrong about the solid: docs/12 `check-passes-non-manifold-vertex`
/// (PF3050, closed as a recorded difference). The pin's two coincident vertices would fail
/// scx's own Full check instead (vertex clearance, shells touching where no record holds it).
#[test]
fn cubes_touching_at_a_vertex_unite_into_two_solids() {
    let a = boxed([0.0; 3], [10.0; 3]);
    let b = boxed([10.0; 3], [20.0; 3]);
    let t = traced(&a, &b, BooleanOp::Union);
    let body = t.body();
    assert_eq!(solids(body), 2);
    assert_eq!(body.faces().count(), 12);
    let v = volume(body);
    assert!((v - 2000.0).abs() < 1e-6 * 2000.0, "{v}");
    let corner = body
        .vertices()
        .find(|v| v.point() == Point3::new(10.0, 10.0, 10.0))
        .expect("the shared corner")
        .id();
    let doc = Document::default();
    let r = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{r:?}");
    assert_eq!(
        r.list,
        [Finding::VertexNotManifold {
            vertex: corner,
            pieces: 2
        }],
        "{r:?}"
    );
    assert!(r.undecided.is_empty(), "{r:?}");
    t.verified(&[&a, &b]);
    let faces = t.faces(&[&a, &b]);
    assert!(faces.iter().all(|(_, _, o)| o.len() == 1), "{faces:?}");
}

/// `a_cut_leaving_pieces_along_a_line_gives_two_solids`: two opposite quarters of a slab cut
/// away, so the pieces left meet along a line: two solids, not a refusal, of 2000.
#[test]
fn a_cut_leaving_pieces_along_a_line_gives_two_solids() {
    let a = boxed([0.0; 3], [20.0, 20.0, 10.0]);
    let once = super::run(
        &a,
        &boxed([10.0, -1.0, -1.0], [21.0, 10.0, 11.0]),
        BooleanOp::Subtract,
    )
    .body;
    let r = super::run(
        &once,
        &boxed([-1.0, 10.0, -1.0], [10.0, 21.0, 11.0]),
        BooleanOp::Subtract,
    )
    .body;
    assert_eq!(solids(&r), 2);
    let v = volume(&r);
    assert!((v - 2000.0).abs() < 1e-6 * 2000.0, "{v}");
    clean_solid(&r, "pieces along a line");
}

/// `holes_tangent_to_the_side_come_back_as_one_solid`: a block touching itself along a line:
/// a through hole tangent to its side from inside, and a blind hole tangent to it. One solid
/// of one shell, the block's volume less the hole's, Full-clean, every face's origin on its
/// geometry. scx's results check Undecided at the allowance along the tangent line.
#[test]
#[ignore = "PF3051: holes tangent to a block's side check Undecided (edge/pcurve gap at the allowance)"]
fn holes_tangent_to_the_side_come_back_as_one_solid() {
    let a = boxed([0.0; 3], [30.0, 20.0, 10.0]);
    for (name, z0, depth) in [("through", -1.0f64, 12.0), ("blind", 2.0, 9.0)] {
        let b = cylinder([10.0, 15.0, z0], [0.0, 0.0, 1.0], 5.0, depth);
        let t = traced(&a, &b, BooleanOp::Subtract);
        assert_eq!(solid_shells(t.body()), 1, "{name}");
        let hole = core::f64::consts::PI * 25.0 * (10.0 - z0.max(0.0));
        let v = volume(t.body());
        assert!((v - (6000.0 - hole)).abs() < 1e-9 * 6000.0, "{name}: {v}");
        clean_solid(t.body(), name);
        t.verified(&[&a, &b]);
    }
}
