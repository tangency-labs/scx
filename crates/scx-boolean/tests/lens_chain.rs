// Written for solidcorex. Apache-2.0.
//! A face thinner than the resolution with one edge on one side and a chain of edges on the other, left
//! in a result by an operand (PF7022): when it is one place with the chain, which edges it becomes, and
//! what the history, the marks and the warnings say of them.
//!
//! The body is a block, 10 by 10 by 20 deep, whose top falls away from its front edge. The front edge,
//! `A` to its last corner along `y = 0`, and a ridge of straight lines beside it bound a thin flat face:
//! the front of the block is across the one edge, and each line of the ridge has a slope of its own
//! across it. The operation takes a notch out of the block's foot, far from all of these.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceRecord, Origin,
    RegionId, ShellRecord, VertexId, VertexRecord,
};
use scx_check::Contacts;
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

/// The resolution, in mm.
const Z: f64 = 1e-5;

/// The block, and the names of what the thin face is made of.
struct Block {
    body: Brep,
    thin: FaceId,
    front: FaceId,
    /// The front edge, and whether it runs from `A`.
    one: EdgeId,
    forward: bool,
    /// The ridge's lines from `A`, and its corners between them.
    chain: Vec<EdgeId>,
    joints: Vec<VertexId>,
    volume: f64,
}

/// How loose each edge of the thin face is, in multiples of the resolution, `None` for no record: the
/// one's, then the chain's from `A`.
type Loose<'a> = &'a [Option<f64>];

/// The block whose ridge runs from (0, 0) through `ridge` to (10, 0). `turned` numbers the corners from
/// the other end, so every edge runs the other way.
fn block(ridge: &[[f64; 2]], loose: Loose<'_>, owed: Option<Owed>, turned: bool) -> Block {
    block_with(ridge, loose, owed, turned, None)
}

/// [`block`], each line of its ridge proved to lie within `crossing` mm of where its two faces cross.
fn block_with(
    ridge: &[[f64; 2]],
    loose: Loose<'_>,
    owed: Option<Owed>,
    turned: bool,
    crossing: Option<f64>,
) -> Block {
    let doc = Document::default();
    let mut top = vec![[0.0, 0.0]];
    top.extend_from_slice(ridge);
    top.push([10.0, 0.0]);
    let n = top.len();
    // corners: the ridge at z = 0; the ends of its slopes at y = 10, each falling 1 in 2; and the foot
    let mut corners: Vec<Point3> = top.iter().map(|&[x, y]| Point3::new(x, y, 0.0)).collect();
    corners.extend(
        top.iter()
            .map(|&[x, y]| Point3::new(x, 10.0, -0.5 * (10.0 - y))),
    );
    corners.extend(
        [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]].map(|[x, y]| Point3::new(x, y, -20.0)),
    );
    let foot = 2 * n;
    // the thin face looks up: along the front from A, back along the ridge
    let mut rings: Vec<Vec<usize>> = vec![std::iter::once(0).chain((1..n).rev()).collect()];
    for k in 0..n - 1 {
        rings.push(vec![k, k + 1, n + k + 1, n + k]);
    }
    rings.push(vec![0, foot, foot + 1, n - 1]);
    rings.push(vec![n - 1, foot + 1, foot + 2, 2 * n - 1]);
    rings.push((n..2 * n).chain([foot + 2, foot + 3]).collect());
    rings.push(vec![0, n, foot + 3, foot]);
    rings.push(vec![foot, foot + 3, foot + 2, foot + 1]);

    let mut draft = Draft::new();
    let m = corners.len();
    let mut ids: Vec<Option<VertexId>> = vec![None; m];
    let order: Vec<usize> = if turned {
        (0..m).rev().collect()
    } else {
        (0..m).collect()
    };
    for i in order {
        ids[i] = Some(draft.add_vertex(VertexRecord::new(corners[i])).unwrap());
    }
    let id = |i: usize| ids[i].unwrap();
    let outer = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let solid = draft.add_region(true).unwrap();
    let inner = draft.add_shell(ShellRecord::new(solid)).unwrap();
    let mut lines: Vec<([usize; 2], EdgeId)> = Vec::new();
    let mut faces = Vec::new();
    for ring in &rings {
        let mut uses = Vec::new();
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let ahead = id(a) < id(b);
            let pair = if ahead { [a, b] } else { [b, a] };
            let known = lines.iter().find(|(k, _)| *k == pair).map(|l| l.1);
            let e = known.unwrap_or_else(|| {
                let [p, q] = pair.map(|i| corners[i]);
                let e = draft
                    .add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: Curve::Line(Line::new(p, q - p).unwrap()),
                            interval: Extent1d::new(0.0, 1.0).unwrap(),
                        },
                        pair.map(id),
                    ))
                    .unwrap();
                lines.push((pair, e));
                e
            });
            let sense = if ahead {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            uses.push((e, sense));
        }
        // the ring's plane, by its longest pair of sides
        let at = |i: usize| corners[ring[i % ring.len()]];
        let normal = (0..ring.len())
            .map(|i| (at(i) - at(0)).cross(at(i + 1) - at(0)))
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, v| s + v);
        let along = (0..ring.len())
            .map(|i| at(i + 1) - at(i))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
            .unwrap();
        let plane = Surface::Plane(Plane::new(Frame::new(at(0), normal, along).unwrap()));
        let loops = draft.exact_loops(&plane, &[uses], &doc).unwrap();
        faces.push(
            draft
                .add_face(FaceRecord::new(plane, [outer, inner], loops))
                .unwrap(),
        );
    }
    let edge = |a: usize, b: usize| {
        let on = |k: &[usize; 2]| *k == [a, b] || *k == [b, a];
        lines.iter().find(|(k, _)| on(k)).unwrap().1
    };
    let one = edge(0, n - 1);
    let chain: Vec<EdgeId> = (0..n - 1).map(|k| edge(k, k + 1)).collect();
    let recorded = |zones: f64, basis| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(zones * Z)).unwrap(),
            basis,
        })
    };
    for (&e, of) in std::iter::once(&one).chain(&chain).zip(loose) {
        if let Some(zones) = *of {
            draft.edge_mut(e).unwrap().accuracy = Some(recorded(zones, Basis::Measured));
        }
    }
    if let Some(bound) = crossing.map(Length::from_mm) {
        for &e in &chain {
            draft.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(bound).unwrap(),
                basis: Basis::Certified(Cert {
                    claim: Claim::CurveToIntersection,
                    bound,
                    method: Method::Interval,
                    reads: Reads::NONE,
                }),
            }));
        }
    }
    if let Some(owed) = owed {
        let zones = loose[0].unwrap_or(0.5);
        draft.edge_mut(one).unwrap().accuracy = Some(recorded(zones, Basis::Sampled { owed }));
    }
    // what the slopes cut off the block: over y from the ridge to 10, half that deep at the back
    let cut: f64 = top
        .windows(2)
        .map(|w| {
            let [[x, y], [u, v]] = [w[0], w[1]];
            let (p, q) = (10.0 - y, 10.0 - v);
            (u - x) * (p * p + p * q + q * q) / 12.0
        })
        .sum();
    let forward = id(0) < id(n - 1);
    let joints = (1..n - 1).map(id).collect();
    let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    Block {
        body,
        thin: faces[0],
        front: faces[n],
        one,
        forward,
        chain,
        joints,
        volume: 2000.0 - cut,
    }
}

/// The notch taken from the foot, 1 by 1 by 1 of it in the block.
fn notch() -> Brep {
    let frame = Frame::new(
        Point3::new(6.0, 6.0, -21.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let sides = [1.0, 1.0, 2.0].map(Length::from_mm);
    made::block(&frame, sides, &Document::default())
        .unwrap()
        .body
}

/// The operation on the block and the notch: the block less it, or, the block second, what it has in
/// common with a slab that holds all of it but the last millimetre of its foot.
fn run(b: &Block, first: bool) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (done, want) = if first {
        let done = boolean(&b.body, &notch(), BooleanOp::Subtract, &mut cx).unwrap();
        (done, b.volume - 1.0)
    } else {
        let frame = Frame::new(
            Point3::new(-5.0, -5.0, -19.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let slab = made::block(&frame, [20.0, 20.0, 25.0].map(Length::from_mm), &doc).unwrap();
        let done = boolean(&slab.body, &b.body, BooleanOp::Intersect, &mut cx).unwrap();
        (done, b.volume - 100.0)
    };
    scx_check::contract(&done.body, &mut cx, Contacts::Refused).unwrap();
    let v = scx_mass::volume(
        &done.body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // the thin face taken out: under 1e-3 mm² of it, moved under 1e-4
    assert!((v.value - want).abs() < 1e-6, "{} for {want}", v.value);
    done
}

/// What the warnings name of the thin face going into a chain: each edge kept, and the one gone.
fn named(done: &Done<NoItems>) -> Vec<(EdgeId, EdgeId)> {
    let kinds = done.report.warnings.iter().map(|w| w.kind);
    kinds
        .filter_map(|k| match k {
            WarningKind::ChainedLensDropped { kept, gone } => Some((kept, gone)),
            _ => None,
        })
        .collect()
}

/// How loose one edge is counts beside that edge alone. A ridge three times the resolution high, its
/// first line loose enough to reach the front edge and the others not: the others are farther than
/// either's reach from it, so the face is a real one, and stays. The front of the block is unrelated to
/// what is loose. The same with the loose line short and the ridge's top on the lines past it, and with
/// the last line the loose one.
#[test]
fn a_loose_edge_lends_its_reach_to_no_other() {
    let (three, half) = (3.0 * Z, 0.5 * Z);
    let (loose, tight) = (Some(5.0), Some(1.0));
    let cases: [(&[[f64; 2]], Loose<'_>); 4] = [
        (&[[5.0, three]], &[tight, loose, tight]),
        (&[[5.0, three]], &[tight, tight, loose]),
        (&[[1.0, half], [5.0, three]], &[tight, loose, tight, tight]),
        (&[[5.0, three], [9.0, half]], &[tight, tight, tight, loose]),
    ];
    for (n, (ridge, loose)) in cases.into_iter().enumerate() {
        for turned in [false, true] {
            let b = block(ridge, loose, None, turned);
            let done = run(&b, true);
            let tag = format!("case {n}, turned {turned}");
            assert_eq!(named(&done), [], "{tag}");
            assert!(done.body.removed().is_empty(), "{tag}");
            assert!(done.body.face(b.thin).is_some(), "{tag}: the face stays");
            let uses = done.body.edge(b.one).unwrap().fins().count();
            assert_eq!(uses, 2, "{tag}: the front edge is still the two faces'");
        }
    }
}

/// A ridge within the reach of the edges beside each other goes, and the front edge with it, onto the
/// chain: the front of the block then runs along every line of the ridge in its order. The history names
/// the front edge as an origin of each of them and of each corner between, whichever way it ran and
/// whichever operand it was; a proof it owed is owed by all of them; and the warnings name them all.
#[test]
fn the_edge_a_chain_replaces_is_in_the_history_of_all_of_it() {
    let (half, three) = (0.5 * Z, 3.0 * Z);
    let owed = Owed::PinRetry;
    let cases: [(&[[f64; 2]], Loose<'_>); 4] = [
        (&[[5.0, half]], &[None; 3]),
        (&[[1.0, half], [5.0, 0.8 * Z]], &[None; 4]),
        // the front edge is as loose as the ridge is high, all along it
        (&[[5.0, three]], &[Some(5.0), None, None]),
        // a loose line, and the ridge no higher than the others reach
        (&[[5.0, half]], &[None, Some(5.0), None]),
    ];
    let mut ways = [0; 2];
    for (n, (ridge, loose)) in cases.into_iter().enumerate() {
        for (turned, first) in [(false, true), (true, true), (false, false), (true, false)] {
            let b = block(ridge, loose, Some(owed), turned);
            ways[usize::from(b.forward)] += 1;
            let done = run(&b, first);
            let tag = format!("case {n}, turned {turned}, first {first}");
            let edges = &done.changes.edges;
            let vertices = &done.changes.vertices;
            let of = |x: Entity, o: &Origin| match (*o, x) {
                (Origin::Edge(e), Entity::Edge(x)) => first && e == x,
                (Origin::Vertex(v), Entity::Vertex(x)) => first && v == x,
                (Origin::Operand(_, e), x) => !first && e == x,
                _ => false,
            };
            // every edge and vertex of the result with `x` in its history
            let to_edges = |x: Entity| {
                let made = edges
                    .created
                    .iter()
                    .filter(|(_, o)| o.iter().any(|o| of(x, o)));
                let took = edges.merged.iter().filter(|m| {
                    m.taken.iter().any(|o| of(x, o))
                        || first && m.absorbed.iter().any(|&e| Entity::Edge(e) == x)
                });
                let mut to: Vec<EdgeId> =
                    made.map(|m| m.0).chain(took.map(|m| m.survivor)).collect();
                if let (true, Entity::Edge(e)) = (first, x) {
                    to.extend(done.body.edge(e).map(|_| e));
                }
                to.retain(|&e| done.body.edge(e).is_some());
                to.sort_unstable();
                to.dedup();
                to
            };
            let to_vertices = |x: Entity| {
                let made = vertices
                    .created
                    .iter()
                    .filter(|(_, o)| o.iter().any(|o| of(x, o)));
                let took = vertices
                    .merged
                    .iter()
                    .filter(|m| m.taken.iter().any(|o| of(x, o)));
                let mut to: Vec<VertexId> =
                    made.map(|m| m.0).chain(took.map(|m| m.survivor)).collect();
                if let (true, Entity::Vertex(v)) = (first, x) {
                    to.extend(done.body.vertex(v).map(|_| v));
                }
                to.sort_unstable();
                to.dedup();
                to
            };
            let chain: Vec<EdgeId> = b
                .chain
                .iter()
                .map(|&e| {
                    let to = to_edges(Entity::Edge(e));
                    assert_eq!(to.len(), 1, "{tag}: {e:?} is one edge, {to:?}");
                    to[0]
                })
                .collect();
            let joints: Vec<VertexId> = b
                .joints
                .iter()
                .map(|&v| {
                    let to = to_vertices(Entity::Vertex(v));
                    assert_eq!(to.len(), 1, "{tag}: {v:?} is one vertex, {to:?}");
                    to[0]
                })
                .collect();
            // the front edge became all of the chain, and nothing else
            let mut all = chain.clone();
            all.sort_unstable();
            assert_eq!(to_edges(Entity::Edge(b.one)), all, "{tag}: {edges:?}");
            let on_joints = to_vertices(Entity::Edge(b.one));
            for v in &joints {
                assert!(on_joints.contains(v), "{tag}: {v:?} of {vertices:?}");
            }
            // the mark it carried is on all of them
            for &e in &chain {
                let owes = done
                    .body
                    .edge(e)
                    .unwrap()
                    .accuracy()
                    .and_then(|r| r.basis.owes());
                assert_eq!(owes, Some(owed), "{tag}: {e:?}");
            }
            for &v in &joints {
                let owes = done
                    .body
                    .vertex(v)
                    .unwrap()
                    .accuracy()
                    .and_then(|r| r.basis.owes());
                assert_eq!(owes, Some(owed), "{tag}: {v:?}");
            }
            // the warnings name the whole replacement
            let told = named(&done);
            let mut kept: Vec<EdgeId> = told.iter().map(|t| t.0).collect();
            kept.sort_unstable();
            assert_eq!(kept, all, "{tag}");
            assert!(
                told.iter().all(|t| t.1 == told[0].1),
                "{tag}: one edge gone"
            );
            assert!(!first || told[0].1 == b.one, "{tag}: {told:?}");
            // the front runs along the chain, end to end
            let front = done
                .body
                .faces()
                .find(|f| {
                    let mut uses = f.uses().map(|u| u.edge().id());
                    let whole = chain.iter().all(|&e| f.uses().any(|u| u.edge().id() == e));
                    whole && uses.any(|e| !chain.contains(&e))
                })
                .unwrap_or_else(|| panic!("{tag}: no face along the whole chain"));
            assert!(!first || front.id() == b.front, "{tag}");
            let uses: Vec<EdgeId> = front.uses().map(|u| u.edge().id()).collect();
            let at: Vec<usize> = chain
                .iter()
                .map(|e| uses.iter().position(|u| u == e).unwrap())
                .collect();
            let m = uses.len();
            let up = at.windows(2).all(|w| w[1] == (w[0] + 1) % m);
            let down = at.windows(2).all(|w| w[0] == (w[1] + 1) % m);
            assert!(up || down, "{tag}: the chain in its order, {at:?} of {m}");
        }
    }
    assert!(
        ways.iter().all(|&w| w > 0),
        "the front edge ran both ways: {ways:?}"
    );
}

/// Each line of the ridge, proved on the crossing of the two faces it had, bounds the front of the block
/// once the thin face is out, and stands off it by its own height there. Its record says so for that line:
/// no less than its height, no crossing claimed, and a low line does not state the height of a high one.
#[test]
fn each_edge_of_a_chain_states_its_own_distance_from_the_wall_it_is_given() {
    let ridges: [&[[f64; 2]]; 2] = [
        &[[4.0, 0.2 * Z], [7.0, 0.8 * Z]],
        &[[2.0, 0.8 * Z], [4.0, 0.2 * Z], [7.0, 0.1 * Z]],
    ];
    for ridge in ridges {
        let heights: Vec<f64> = std::iter::once(0.0)
            .chain(ridge.iter().map(|p| p[1]))
            .chain([0.0])
            .collect();
        for turned in [false, true] {
            let b = block_with(ridge, &[], None, turned, Some(2e-12));
            let done = run(&b, true);
            assert!(done.body.face(b.thin).is_none(), "the thin face is out");
            for (&e, ends) in b.chain.iter().zip(heights.windows(2)) {
                let far = ends[0].max(ends[1]);
                let r = done.body.edge(e).unwrap().accuracy().unwrap();
                let tag = format!("{ridge:?}, turned {turned}, {e:?} {far:e} off: {r:?}");
                let stated = r.acc.length().mm();
                assert!(stated >= far, "{tag}");
                assert!(stated < far + 0.1 * Z, "another line's height: {tag}");
                let Basis::Certified(c) = r.basis else {
                    panic!("no certificate: {tag}");
                };
                assert_eq!(c.claim, Claim::CurveOnSurfaces, "{tag}");
                assert!(c.bound.mm() >= far, "{tag}");
            }
        }
    }
}

/// A block with a ridge of two lines, notched on every budget up to well past the first that is enough: a
/// short one says that it ran out, and none gives a body that keeps the thin face.
#[test]
fn a_thin_face_measured_short_of_budget_is_not_kept() {
    let b = block(&[[2.0, 0.5 * Z]], &[None; 4], Some(Owed::PinRetry), false);
    let (doc, stop) = (Document::default(), Stop::new());
    let run = |settings: Settings| {
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(&b.body, &notch(), BooleanOp::Subtract, &mut cx)
    };
    let full = run(Settings::new()).unwrap().body;
    assert!(full.face(b.thin).is_none(), "the thin face is out");
    let mut wrong = Vec::new();
    let mut built = 0;
    for limit in 0..1000 {
        match run(Settings::new().with_budget(limit)) {
            Ok(done)
                if done.body.face(b.thin).is_none()
                    && done.body.faces().len() == full.faces().len() =>
            {
                built += 1;
            }
            Ok(done) => wrong.push(format!("{limit}: {} faces", done.body.faces().len())),
            Err(e) if e.kind() == ErrorKind::Exhausted => {}
            Err(e) => wrong.push(format!("{limit}: {e:?}")),
        }
    }
    assert!(
        wrong.is_empty(),
        "{built} built, {} wrong: {wrong:?}",
        wrong.len()
    );
    assert!((1..1000).contains(&built), "{built}");
}

/// The front edge is cut where the ridge has its corners, and the piece at its own start is still that
/// edge: the ridge's line there absorbs it, and each other line takes in a piece made from it. So with one
/// corner and with two, and whichever end the front edge starts at.
#[test]
fn the_line_at_the_front_edge_s_start_absorbs_it_and_the_others_take_a_piece() {
    let ridges: [&[[f64; 2]]; 2] = [&[[2.0, 0.5 * Z]], &[[1.0, 0.5 * Z], [5.0, 0.8 * Z]]];
    for ridge in ridges {
        let mut ways = [0; 2];
        for turned in [false, true] {
            let b = block(ridge, &[None; 4], Some(Owed::PinRetry), turned);
            ways[usize::from(b.forward)] += 1;
            let done = run(&b, true);
            let edges = &done.changes.edges.merged;
            let at_start = if b.forward { 0 } else { b.chain.len() - 1 };
            for (k, &e) in b.chain.iter().enumerate() {
                let tag = format!("{ridge:?}, forward {}, line {k}: {edges:?}", b.forward);
                let of: Vec<_> = edges.iter().filter(|m| m.survivor == e).collect();
                assert_eq!(of.len(), 1, "{tag}");
                let whole = of[0].absorbed.contains(&b.one);
                let piece = of[0].taken.contains(&Origin::Edge(b.one));
                assert_eq!((whole, piece), (k == at_start, k != at_start), "{tag}");
            }
        }
        assert_eq!(ways, [1, 1], "the front edge ran both ways");
    }
}
