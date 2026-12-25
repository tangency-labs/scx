// Written for solidcorex. Apache-2.0.
//! Histories joined at a Boolean (PF595, research 90 N6): each result face traced back to
//! the operand and the operand face it came from, through `Changes::join`, alone and
//! chained; the edges born where the operands meet are new (`Free`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Changes, Document, EdgeId, Entity, EntityChanges, FaceId, Operand, Origin, Tracked,
};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    scx_testkit::bodies::made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap()
}

const fn op(k: u32) -> Operand {
    Operand::from_raw(k)
}

/// The plane a box face lies on: the axis all its vertices share a coordinate on, and that
/// coordinate.
fn plane(body: &Brep, f: FaceId) -> (usize, i64) {
    let pts: Vec<[f64; 3]> = body
        .face(f)
        .unwrap()
        .loops()
        .flat_map(|l| l.uses().map(|u| u.start().point()))
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let axis = (0..3)
        .find(|&i| pts.iter().all(|p| (p[i] - pts[0][i]).abs() < 1e-9))
        .expect("a box face");
    #[allow(clippy::cast_possible_truncation)]
    (axis, (pts[0][axis] * 1e6).round() as i64)
}

/// The operand faces `f` of `h`'s result came from, as (operand, face).
fn sources(h: &Changes, f: FaceId) -> Vec<(u32, FaceId)> {
    h.faces
        .origins(f)
        .expect("every face of a joined history from sources is created")
        .iter()
        .map(|o| match *o {
            Origin::Operand(k, Entity::Face(g)) => (k.raw(), g),
            o => panic!("face {f:?} from {o:?}"),
        })
        .collect()
}

/// Checks every face of `body` lies on the plane of each operand face it came from, and
/// counts the faces from each operand: `[from 0, from 1, from 2, from both 0 and 1]`.
fn traced(h: &Changes, body: &Brep, operands: &[&Brep]) -> [usize; 4] {
    let mut n = [0; 4];
    for f in body.faces() {
        let from = sources(h, f.id());
        for &(k, g) in &from {
            assert_eq!(
                plane(body, f.id()),
                plane(operands[k as usize], g),
                "face {:?} lies on operand {k}'s face {g:?}",
                f.id()
            );
        }
        match from.as_slice() {
            [(k, _)] => n[*k as usize] += 1,
            [(0, _), (1, _)] => n[3] += 1,
            other => panic!("face {:?} from {other:?}", f.id()),
        }
    }
    n
}

/// The edges born where the operands meet: new in the joined history, no operand's edge
/// among their origins, which name instead the face of each operand they lie on.
fn new_edges(h: &Changes, body: &Brep) -> usize {
    body.edges()
        .filter(|e| {
            let origins = h.edges.origins(e.id()).unwrap().as_slice();
            let carried = origins
                .iter()
                .any(|o| matches!(o, Origin::Operand(_, Entity::Edge(_))));
            if carried {
                return false;
            }
            let mut faces: Vec<u32> = origins
                .iter()
                .map(|o| match *o {
                    Origin::Operand(k, Entity::Face(_)) => k.raw(),
                    o => panic!("new edge {:?} from {o:?}", e.id()),
                })
                .collect();
            faces.dedup();
            assert_eq!(faces.len(), 2, "edge {:?} lies on both operands", e.id());
            true
        })
        .count()
}

/// Two leaves under operands 0 and 1, joined through their Boolean.
fn joined(a: &Brep, b: &Brep, which: BooleanOp) -> (Done<NoItems>, Changes) {
    let d = run(a, b, which);
    let h = Changes::of_operand(a, op(0)).join(
        &Changes::of_operand(b, op(1)),
        d.changes.clone(),
        &d.body,
        op(1),
    );
    (d, h)
}

fn tens() -> (Brep, Brep) {
    (cuboid([0.0; 3], [10.0; 3]), cuboid([5.0; 3], [15.0; 3]))
}

#[test]
fn a_union_traces_each_face_to_one_operand_face() {
    let (a, b) = tens();
    let (d, h) = joined(&a, &b, BooleanOp::Union);
    assert_eq!(traced(&h, &d.body, &[&a, &b]), [6, 6, 0, 0]);
    // Where the boxes cross: six edges new, told apart from those carried over.
    assert_eq!(new_edges(&h, &d.body), 6);
    assert_eq!(d.body.edges().count() - new_edges(&h, &d.body), 24);
}

#[test]
fn a_subtraction_traces_the_pocket_to_the_tool() {
    let (a, b) = tens();
    let (d, h) = joined(&a, &b, BooleanOp::Subtract);
    assert_eq!(traced(&h, &d.body, &[&a, &b]), [6, 3, 0, 0]);
    assert_eq!(new_edges(&h, &d.body), 6);
}

#[test]
fn an_intersection_traces_three_faces_to_each_operand() {
    let (a, b) = tens();
    let (d, h) = joined(&a, &b, BooleanOp::Intersect);
    assert_eq!(traced(&h, &d.body, &[&a, &b]), [3, 3, 0, 0]);
    assert_eq!(new_edges(&h, &d.body), 6);
}

#[test]
fn coplanar_faces_carry_both_operands() {
    // Side by side, overlapping in x, flush top and bottom and at the back: the faces on
    // those three planes hold one face of each operand.
    let a = cuboid([0.0; 3], [10.0; 3]);
    let b = cuboid([5.0, 0.0, 0.0], [15.0, 10.0, 10.0]);
    let (d, h) = joined(&a, &b, BooleanOp::Union);
    let [only_a, only_b, _, both] = traced(&h, &d.body, &[&a, &b]);
    assert_eq!((only_a, only_b, both), (1, 1, 4));
}

#[test]
fn a_chained_history_traces_through_both_booleans() {
    // (A ∪ B) − C: C bores through A's part, so its walls are faces of C.
    let (a, b) = tens();
    let c = cuboid([2.0, 2.0, -1.0], [4.0, 4.0, 20.0]);
    let (d1, h1) = joined(&a, &b, BooleanOp::Union);
    let d2 = run(&d1.body, &c, BooleanOp::Subtract);
    let h2 = h1.join(
        &Changes::of_operand(&c, op(2)),
        d2.changes.clone(),
        &d2.body,
        op(2),
    );
    assert_eq!(traced(&h2, &d2.body, &[&a, &b, &c]), [6, 6, 4, 0]);
    // The union's six crossing edges and the bore's eight are new; nothing else.
    assert_eq!(new_edges(&h2, &d2.body), 6 + 8);
    // A face of A cut by the bore is two-holed, but still A's top: one face of A.
    let tops: Vec<_> = d2
        .body
        .faces()
        .filter(|f| plane(&d2.body, f.id()) == (2, 10_000_000))
        .map(|f| sources(&h2, f.id()))
        .collect();
    assert_eq!(tops.len(), 1);
    assert_eq!(tops[0].len(), 1);
    assert_eq!(tops[0][0].0, 0);
}

#[test]
fn a_join_from_the_operands_as_given_is_the_boolean_itself() {
    // Both histories empty: A is the start body, B the start of operand 1, so the join
    // names what the Boolean names.
    let (a, b) = tens();
    for which in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
        let d = run(&a, &b, which);
        let h = Changes::default().join(&Changes::default(), d.changes.clone(), &d.body, op(1));
        assert_eq!(h, d.changes, "{which:?}");
    }
}

/// The union of `operands` as a merge selects it: changes against operand 0, the others
/// named as operands `1..`.
fn united(operands: &[&Brep]) -> Done<NoItems> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let rule = scx_boolean::Rule {
        solid: &|m: scx_boolean::Membership| m != scx_boolean::Membership::NONE,
        faces: scx_boolean::Faces::Boundary,
    };
    scx_boolean::merge(operands, &mut cx)
        .unwrap()
        .select(&rule, &mut cx)
        .unwrap()
}

/// Each face of `body` by the operands `h` traces it to (0 for a kept face of operand 0),
/// sorted.
fn named(h: &Changes, body: &Brep) -> Vec<Vec<u32>> {
    let mut out: Vec<Vec<u32>> = body
        .faces()
        .map(|f| {
            let Some(o) = h.faces.origins(f.id()) else {
                return vec![0];
            };
            let mut k: Vec<u32> = o
                .iter()
                .map(|o| match *o {
                    Origin::Operand(k, Entity::Face(_)) => k.raw(),
                    Origin::Face(_) => 0,
                    o => panic!("face from {o:?}"),
                })
                .collect();
            k.sort_unstable();
            k.dedup();
            k
        })
        .collect();
    out.sort();
    out
}

#[test]
fn join_all_with_empty_histories_renumbers_a_merges_operands() {
    let (a, b) = tens();
    let c = cuboid([-5.0; 3], [2.0; 3]);
    let d = united(&[&a, &b, &c]);
    let empty = Changes::default();
    let h = Changes::default().join_all(
        &[(&empty, op(5)), (&empty, op(7))],
        d.changes.clone(),
        &d.body,
    );
    let renamed = |v: Vec<Vec<u32>>| -> Vec<Vec<u32>> {
        v.into_iter()
            .map(|k| k.into_iter().map(|k| [0, 5, 7][k as usize]).collect())
            .collect()
    };
    assert_eq!(named(&h, &d.body), renamed(named(&d.changes, &d.body)));
    // As given, nothing changes.
    let same = Changes::default().join_all(
        &[(&empty, op(1)), (&empty, op(2))],
        d.changes.clone(),
        &d.body,
    );
    assert_eq!(same, d.changes);
}

#[test]
fn a_merge_joined_through_a_group_union_names_the_bodies_it_started_from() {
    // B and C united first, then merged with A, traces each face to the same operands as
    // the merge of all three.
    let (a, b) = tens();
    let c = cuboid([-5.0; 3], [2.0; 3]);
    let direct = united(&[&a, &b, &c]);
    let group = united(&[&b, &c]);
    let empty = Changes::default();
    let history = Changes::default().join_all(&[(&empty, op(2))], group.changes, &group.body);
    let d = united(&[&a, &group.body]);
    let h = Changes::default().join_all(&[(&history, op(1))], d.changes, &d.body);
    assert_eq!(named(&h, &d.body), named(&direct.changes, &direct.body));
    // Six faces of each box: C's three inner faces each keep an L outside A.
    assert_eq!(named(&h, &d.body).len(), 18);
}

/// Where an entity of a box-sided body lies: the coordinates all its vertices share, each to
/// 1e-6 (one for a face, two for an edge, three for a vertex), `None` for the others.
fn place(body: &Brep, e: Entity) -> [Option<i64>; 3] {
    let at: Vec<Point3> = match e {
        Entity::Face(f) => body
            .face(f)
            .unwrap()
            .loops()
            .flat_map(|l| l.uses().map(|u| u.start().point()))
            .collect(),
        Entity::Edge(e) => {
            let e = body.edge(e).unwrap();
            vec![e.start().point(), e.end().point()]
        }
        Entity::Vertex(v) => vec![body.vertex(v).unwrap().point()],
        other => panic!("{other:?}"),
    };
    let at: Vec<[f64; 3]> = at.iter().map(|p| [p.x, p.y, p.z]).collect();
    [0, 1, 2].map(|i| {
        #[allow(clippy::cast_possible_truncation)]
        at.iter()
            .all(|p| (p[i] - at[0][i]).abs() < 1e-9)
            .then(|| (at[0][i] * 1e6).round() as i64)
    })
}

/// `changes` maps `from` to `to` by where things lie, both ways: each of `from`'s entities to
/// exactly those of `to` in its place (none where none is there, and then it is `removed`), and
/// each of `to`'s back to exactly those of `from`.
fn maps_by_place<I: Tracked>(k: &EntityChanges<I>, from: (&Brep, &[I]), to: (&Brep, &[I])) {
    let ((p, old), (u, new)) = (from, to);
    for &e in old {
        let mut went = k.kept(e);
        went.sort_unstable();
        let mut there: Vec<I> = new
            .iter()
            .copied()
            .filter(|&n| place(u, n.into()) == place(p, e.into()))
            .collect();
        there.sort_unstable();
        assert_eq!(went, there, "{e:?} at {:?}", place(p, e.into()));
        // once: live under its own id, or gone and listed once
        let gone = k.removed.iter().filter(|&&r| r == e).count()
            + k.merged.iter().filter(|m| m.absorbed.contains(&e)).count();
        assert_eq!(gone, usize::from(!new.contains(&e)), "{e:?}");
    }
    for &n in new {
        let made = k.created.iter().filter(|(c, _)| *c == n).count();
        assert_eq!(made, usize::from(!old.contains(&n)), "{n:?} made or kept");
        let mut from: Vec<I> = old
            .iter()
            .copied()
            .filter(|&e| k.kept(e).contains(&n))
            .collect();
        from.sort_unstable();
        let mut there: Vec<I> = old
            .iter()
            .copied()
            .filter(|&e| place(p, e.into()) == place(u, n.into()))
            .collect();
        there.sort_unstable();
        assert_eq!(from, there, "{n:?} at {:?}", place(u, n.into()));
    }
}

/// Row `PF7095`: a bar cut two ways, its two parts united. Whatever is left in both, in one, or
/// in neither, each face, edge and vertex of the bar is accounted for once and by its place,
/// whichever part leads, and each of the result's is made from what it lies on. The round bar's
/// seam is in both parts, one lying on the other, and the middle cut leaves two pieces of it.
#[test]
fn two_cuts_of_one_body_united_are_one_edit_of_it() {
    two_cuts_reunited(&cuboid([0.0; 3], [30.0, 10.0, 10.0]), "square");
    let along = Frame::new(Point3::new(0.0, 5.0, 5.0), Vec3::X, Vec3::Y).unwrap();
    let (r, l) = (Length::from_mm(5.0), Length::from_mm(30.0));
    let round = scx_testkit::bodies::made::cylinder(&along, r, l, &Document::default());
    let round = round.unwrap().body;
    two_cuts_reunited(&round, "round");
}

fn two_cuts_reunited(bar: &Brep, kind: &str) {
    let slab = |a: f64, b: f64| cuboid([a, -1.0, -1.0], [b, 11.0, 11.0]);
    let less = |t: &Brep| run(bar, t, BooleanOp::Subtract);
    for (what, one, two, lumps) in [
        // the two ends each left in one part only: the whole bar again
        ("ends", slab(-1.0, 10.0), slab(20.0, 31.0), 1),
        // the middle out of both, more of it out of each: two pieces of every long face
        ("middle", slab(14.0, 18.0), slab(12.0, 16.0), 2),
        // one part holds the other: the first cut alone
        ("held", slab(20.0, 31.0), slab(15.0, 31.0), 1),
        // one end gone from both
        ("end", slab(-1.0, 10.0), slab(-1.0, 5.0), 1),
    ] {
        for (a, b) in [(&one, &two), (&two, &one)] {
            let (a, b) = (less(a), less(b));
            let union = run(&a.body, &b.body, BooleanOp::Union);
            let u = &union.body;
            assert_eq!(u.lumps().count(), lumps, "{kind} {what}");
            let c = a.changes.reunite(&b.changes, union.changes, u);
            let (f, g): (Vec<_>, Vec<_>) = (
                bar.faces().map(scx_brep::Face::id).collect(),
                u.faces().map(scx_brep::Face::id).collect(),
            );
            maps_by_place(&c.faces, (bar, &f), (u, &g));
            let (f, g): (Vec<_>, Vec<_>) = (
                bar.edges().map(scx_brep::Edge::id).collect(),
                u.edges().map(scx_brep::Edge::id).collect(),
            );
            maps_by_place(&c.edges, (bar, &f), (u, &g));
            let (f, g): (Vec<_>, Vec<_>) = (
                bar.vertices().map(scx_brep::Vertex::id).collect(),
                u.vertices().map(scx_brep::Vertex::id).collect(),
            );
            maps_by_place(&c.vertices, (bar, &f), (u, &g));
            if what == "middle" {
                // every edge along the bar, the round one's seam its only one, is in two pieces
                let along = |b: &Brep, e: EdgeId| place(b, e.into())[0].is_none();
                for e in bar
                    .edges()
                    .map(scx_brep::Edge::id)
                    .filter(|&e| along(bar, e))
                {
                    assert_eq!(c.edges.kept(e).len(), 2, "{kind} {e:?}");
                }
            }
        }
    }
}
