// Written for solidcorex. Apache-2.0.
//! What [`read`] and [`first_crossed`] walk is paid for before it is read (t2's review 1406J): a grant short
//! of it is told as spent and a stop is heard at any payment, the last too.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::op::{NoTrace, Report, Scratch, Settings, Warning, WarningKind, deferred};
use scx_brep::{Document, Merge};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;

use super::super::tests::{paid, prism};
use super::*;
use crate::past_opening::tests::{fail_after, in_cx, steps};
use crate::{Chamfer, insert::blend};

/// A prism of `n` equal sides about the z axis, 10 high.
fn drum(n: u32) -> Brep {
    let plan: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let t = TAU * f64::from(i) / f64::from(n);
            [20.0 * fmath::cos(t), 20.0 * fmath::sin(t)]
        })
        .collect();
    let on = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    in_cx(|cx| prism(&plan, on.unwrap(), 10.0, cx))
}

/// The edges of `body` whose ends both hold.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let point = |v: VertexId| body.vertex(v).unwrap().point();
    let holds = |e: &Edge<'_>| e.ends().into_iter().all(|v| on(point(v)));
    body.edges().filter(holds).map(Edge::id).collect()
}

fn chamfered(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    }]
}

/// What [`read`] finds and its work, which one unit short and a stop at any payment end.
fn ends_of(body: &Brep, asks: &[BlendAsk]) -> ([usize; 2], u64) {
    paid(|budget, cx| {
        let (level, unread) = read(body, asks, &[], &mut Forms::default(), budget, cx)?;
        Ok([level.len(), unread.len()])
    })
}

/// Every edge of a rim picked: no end is alone, and the picks and their ends are paid for all the same.
#[test]
fn a_closed_chain_of_picks_is_paid_for() {
    for n in [6, 96] {
        let body = drum(n);
        let rim = edges(&body, |p| p.z > 5.0);
        assert_eq!(rim.len(), n as usize);
        let (found, work) = ends_of(&body, &chamfered(rim));
        assert_eq!(
            (found, work),
            ([0, 0], u64::from(2 * n).div_ceil(PASSED as u64))
        );
    }
}

/// One upright edge picked: the edges of the end faces it ends on are paid for, and heard, box by box.
#[test]
fn an_end_face_of_many_edges_is_paid_for() {
    for n in [6, 96] {
        let body = drum(n);
        let upright = edges(&body, |p| p.x > 19.999);
        let (found, work) = ends_of(&body, &chamfered(upright));
        assert_eq!(found[0], 0);
        // each edge as it is listed and its box, at either end
        assert!(work * PASSED as u64 >= 4 * u64::from(n - 2), "{n}: {work}");
    }
}

/// A picked edge written as a spline of many poles, straight or with its last pole but one off the line of
/// its ends: every pole is paid for before it is read, at either end of the edge.
#[test]
fn a_spline_that_leaves_its_line_at_the_last_pole_is_paid_for_to_there() {
    let plain = drum(6);
    let upright = edges(&plain, |p| p.x > 19.999)[0];
    let [a, b] = {
        let e = plain.edge(upright).unwrap();
        [e.start().point(), e.end().point()]
    };
    for n in [8_u32, 2048] {
        for late in [false, true] {
            let at = |i: u32| f64::from(i) / f64::from(n - 1);
            let mut knots = vec![0.0];
            knots.extend((0..n).map(at));
            knots.push(1.0);
            // each within the resolution of the edge, the late one not of the line of the ends
            let poles = (0..n).map(|i| {
                let p = a + (b - a) * at(i);
                let off = if i == n - 2 { 0.9e-5 } else { -0.9e-5 };
                [p.x + if late { off } else { 0.0 }, p.y, p.z]
            });
            let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
            let curve = scx_nurbs::NurbsCurve::new(knots, poles.collect(), None).unwrap();
            let mut draft = plain.edit();
            draft.edge_mut(upright).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(curve)),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let body = draft.finish(&Document::default()).unwrap().0;
            let (_, work) = ends_of(&body, &chamfered(vec![upright]));
            assert!(work >= 2 * u64::from(n - 1), "{n} {late}: {work}");
        }
    }
}

/// An end on a crowded face of several: the history and the faces made are read once however many ends there
/// are, the pairs of faces about the end are paid for before they are listed and asked once.
#[test]
fn a_crowded_parted_end_is_paid_for() {
    const FAR: u32 = 10_000;
    let n = 48_u32;
    let body = drum(n);
    let top = edges(&body, |p| p.z > 5.0);
    let pick = edges(&body, |p| p.x > 19.999);
    let mut made = in_cx(|cx| blend(&body, &chamfered(pick.clone()), cx)).unwrap();
    // the face made is taken for the top, so that every side of the drum is beside it
    let rim = made.done.body.edge(top[n as usize / 2]).unwrap();
    let high = |f: &FaceId| {
        let face = made.done.body.face(*f).unwrap();
        face.uses().count() > 4
    };
    let wall = rim.fins().map(|x| x.face).find(high).unwrap();
    made.made[0].face = wall;
    let entries = 500;
    made.done.changes.faces.merged = (0..entries)
        .map(|k| Merge {
            survivor: FaceId::from_raw(FAR + 2 * k),
            absorbed: vec![FaceId::from_raw(FAR + 2 * k + 1)],
            taken: Vec::new(),
        })
        .collect();
    let end = Unread {
        edge: pick[0],
        wall,
        parted: true,
    };
    let on = |ends: usize, limit: u64, stop: &Stop| {
        let (doc, settings) = (Document::default(), Settings::new());
        let mut scratch = Scratch::new();
        let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let mut budget = Budget::new(limit);
        let found = first_crossed(
            &made,
            &body,
            &vec![end; ends],
            &mut Pairs::default(),
            &mut budget,
            &cx,
        );
        (found.map(|u| u.is_some()), budget.used())
    };
    let open = u64::MAX / 2;
    let look = |ends: usize| {
        let (found, work) = on(ends, open, &Stop::new());
        assert!(!found.unwrap());
        work
    };
    // the drum's sides, the top and the chamfer
    let faces = u64::from(n) + 2;
    let pairs = faces * (faces - 1) / 2;
    assert!(pairs > PAIRS as u64);
    let (one, two) = (look(1), look(2));
    // each merge and what it absorbed, and each pair as it is listed and as it is asked
    let history = 2 * u64::from(entries);
    assert!(one >= history + 2 * pairs, "{one}");
    // the second end lists the pairs again and asks none
    assert!(two - one < history + pairs, "{one} {two}");
    // short in the history, in the first pairs listed, and in what is asked of them. A unit less than all of
    // it may still do: a pair is granted its share, and few use theirs up
    for limit in [0, history - 1, history + PAIRS as u64 - 1, one / 4 * 3] {
        let short = on(1, limit, &Stop::new()).0.unwrap_err();
        assert_eq!(short.kind(), ErrorKind::Exhausted, "{limit} of {one}");
    }
    let stop = Stop::new();
    let pays = steps(&stop, "pay", || drop(on(1, open, &stop)));
    for after in [0, pays / 2, pays - 2, pays - 1] {
        let stop = Stop::new();
        let _late = fail_after(&stop, ("pay", after));
        let stopped = on(1, open, &stop).0.unwrap_err();
        assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{after} of {pays}");
    }
}

/// Two cubes of 10 in one body, the second's low corner at `x` and a little up and across.
fn cubes(x: f64) -> Brep {
    let mm = Length::from_mm;
    let (z, along) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    in_cx(|cx| {
        let [one, two] = [[0.0; 3], [x, 2.0, 3.0]].map(|[x, y, z0]| {
            let on = Frame::new(Point3::new(x, y, z0), z, along).unwrap();
            scx_make::block(&on, [mm(10.0); 3], cx).unwrap().body
        });
        let mut draft = one.edit();
        draft.append(&two).unwrap();
        draft.finish(cx.doc).unwrap().0
    })
}

/// Two cubes that cross, or stand 1 apart. A pair the budget ran out on is told as that and not as one that
/// does not cross, though the call has budget left; and whatever is granted, the end's read finds the
/// crossing or is spent: only cubes apart are found clear.
#[test]
fn a_crossing_the_budget_ran_out_on_is_not_told_as_none() {
    let read = |body: &Brep, limit: u64| {
        let near: BTreeSet<FaceId> = body.faces().map(Face::id).collect();
        let (mut pairs, mut budget) = (Pairs::default(), Budget::new(limit));
        let found = in_cx(|cx| faces_crossed(body, &near, &mut pairs, &mut budget, cx)).unwrap();
        assert!(pairs.open.is_empty(), "{limit}");
        (found, pairs.short, budget.used() < limit)
    };
    let (crossed, apart) = (cubes(9.0), cubes(11.0));
    for limit in [500, 100_000] {
        assert_eq!(read(&apart, limit), (false, false, true), "{limit}");
    }
    assert_eq!(read(&crossed, 100_000), (true, false, true));
    assert_eq!(read(&crossed, 500), (false, true, true));

    let plain = drum(6);
    let pick = edges(&plain, |p| p.x > 19.999);
    let mut made = in_cx(|cx| blend(&plain, &chamfered(pick.clone()), cx)).unwrap();
    made.done.changes = scx_brep::Changes::default();
    // a face of each cube taken for the faces made: all but the two opposite ones are beside them
    let tops = |body: &Brep| -> Vec<FaceId> {
        let level = |f: &Face<'_>| f.uses().all(|u| u.start().point().z > 9.0);
        body.faces().filter(level).map(Face::id).collect()
    };
    let mut on = |body: &Brep, limit: u64| {
        let tops = tops(body);
        assert_eq!(tops.len(), 2);
        let first = made.made[0].clone();
        made.made = tops
            .iter()
            .map(|&face| crate::MadeFace {
                face,
                ..first.clone()
            })
            .collect();
        made.done.body = body.clone();
        let end = Unread {
            edge: first.edge,
            wall: tops[0],
            parted: true,
        };
        let mut budget = Budget::new(limit);
        let found =
            in_cx(|cx| first_crossed(&made, body, &[end], &mut Pairs::default(), &mut budget, cx));
        found.map(|u| u.is_some()).map_err(|e| e.kind())
    };
    assert_eq!(on(&crossed, 100_000), Ok(true));
    assert_eq!(on(&apart, 100_000), Ok(false));
    for limit in 0..700 {
        let found = on(&crossed, limit);
        let told = matches!(found, Ok(true) | Err(ErrorKind::Exhausted));
        assert!(told, "{limit}: {found:?}");
    }
}

/// A pair no budget settles is no refusal: both its faces owe the proof, on the body where a record is
/// free, else in a warning beside those the blend gave.
#[test]
fn a_pair_that_cannot_be_told_is_owed() {
    let body = drum(6);
    let edge = edges(&body, |p| p.z > 5.0)[0];
    let [a, b]: [FaceId; 2] = {
        let fins: Vec<FaceId> = body.edge(edge).unwrap().fins().map(|x| x.face).collect();
        fins.try_into().unwrap()
    };
    let mut pairs = Pairs::default();
    pairs.left(&[Undecided::FacesTangent { a, b, edge }]);
    assert!(!pairs.short);
    assert_eq!(pairs.open, BTreeSet::from([a, b]));
    let told = Warning {
        entity: Entity::Edge(edge),
        kind: WarningKind::BlendContactsUnread,
    };
    let fresh = || {
        let report = Report::new(vec![told], Vec::new(), Vec::new(), 0);
        Done::new(body.clone(), scx_brep::Changes::default(), report)
    };
    let of_pairs = |done: &Done<NoItems>| {
        let owed = deferred(&done.body);
        owed.iter().filter(|x| x.1 == Owed::CrossPairs).count()
    };

    let mut free = fresh();
    in_cx(|cx| owe_open(&mut free, &pairs.open, cx));
    assert_eq!(of_pairs(&free), 2);
    assert_eq!(free.report.warnings, vec![told]);

    // every edge and vertex owes another proof
    let mut full = fresh();
    let records: Vec<Entity> = (body.edges().map(|e| Entity::Edge(e.id())))
        .chain(body.vertices().map(|v| Entity::Vertex(v.id())))
        .collect();
    in_cx(|cx| {
        let mark = cx.scratch.owed_mark();
        for &at in &records {
            cx.defer_at(Owed::OwnEdgeCross, Some(at));
        }
        full.settle(cx.scratch, mark);
    });
    assert_eq!(deferred(&full.body).len(), records.len());
    assert_eq!(full.report.warnings, vec![told]);
    in_cx(|cx| owe_open(&mut full, &pairs.open, cx));
    assert_eq!(of_pairs(&full), 0);
    let lost = |w: &Warning| {
        w.kind
            == WarningKind::Deferred {
                owed: Owed::CrossPairs,
            }
    };
    assert!(full.report.warnings.iter().any(lost));
    assert!(full.report.warnings.contains(&told));
}
