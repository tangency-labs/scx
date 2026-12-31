// Written for solidcorex. Apache-2.0.
//! What a part's names say after a blend past an opening and another step (tangency-labs/scx#3373,
//! tangency-labs/scx#3475): the history of both steps as one, held against where everything lies.
//!
//! The block is 70 x 25 x 15 with upright bores of radius 5 about `y = 2` through its front face `y = 0`. They
//! reach 7 in, and every blend reaches farther: a smaller one ends on the bore and fills nothing.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Blended};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, EdgeId, EdgeShape, Entity, FaceId, Origin};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::vector3d::Point3;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, edge_at, extrude_xy, p3, polygon, rect, union};
use crate::unpicked_edge_names::{MODES, SEAMS, blended, bored, pieces, right_first};

/// The faces of `b` that `p` lies inside, away from their edges.
fn faces_at(b: &Brep, p: Point3) -> Vec<FaceId> {
    let (mut budget, stop) = (Budget::new(1 << 24), Stop::new());
    let all = b.faces().map(scx_brep::Face::id);
    all.filter(|f| scx_bodyq::face_interior(b, *f, p, &mut budget, &stop).unwrap())
        .collect()
}

fn face_at(b: &Brep, p: [f64; 3]) -> FaceId {
    let on = faces_at(b, p3(p));
    let [face] = on.as_slice() else {
        panic!("{on:?} at {p:?}");
    };
    *face
}

/// Points inside `f`, over all of it.
fn inside(b: &Brep, f: FaceId) -> Vec<Point3> {
    let f = b.face(f).unwrap();
    let uvs = f.record().inner_uvs();
    uvs.into_iter().map(|uv| f.surface().point(uv)).collect()
}

/// Five points along `e`.
fn along(b: &Brep, e: EdgeId) -> Vec<Point3> {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return Vec::new();
    };
    let at = [0.0, 0.25, 0.5, 0.75, 1.0];
    at.map(|t| curve.point(interval.evaluate(t))).to_vec()
}

/// That `changes`, from `b` to `out`, say of each face what its place says: it leads to the faces of the
/// result it shares a point inside with, and to no others. An edge of `b` outside `picked` leads to
/// nothing that lies off it, and to every edge that lies on it, but for one on a face that comes from an
/// edge or a vertex, the blend's own or its end: that one keeps what the blend said of it.
fn as_they_lie(case: &str, b: &Brep, out: &Brep, changes: &Changes, picked: &[EdgeId]) {
    let mut shared: BTreeSet<(FaceId, FaceId)> = BTreeSet::new();
    let normal_along = |was: FaceId, now: FaceId, p: Point3| {
        let of = |b: &Brep, f: FaceId| {
            let (mut budget, stop) = (Budget::new(1 << 24), Stop::new());
            let uv = scx_bodyq::face_uv(b, f, p, &mut budget, &stop).unwrap().uv;
            b.face(f)
                .unwrap()
                .surface()
                .normal(uv, [scx_nurbs::Approach::Above; 2])
                .unwrap()
        };
        of(b, was).dot(*of(out, now)).abs() > 1.0 - 1e-9
    };
    for now in out.faces().map(scx_brep::Face::id) {
        for p in inside(out, now) {
            let on = faces_at(b, p).into_iter();
            shared.extend(on.filter(|f| normal_along(*f, now, p)).map(|f| (f, now)));
        }
    }
    for was in b.faces().map(scx_brep::Face::id) {
        for p in inside(b, was) {
            let on = faces_at(out, p).into_iter();
            shared.extend(on.filter(|f| normal_along(was, *f, p)).map(|f| (was, f)));
        }
        let leads: BTreeSet<FaceId> = changes.faces.kept(was).into_iter().collect();
        let lies = shared.iter().filter(|s| s.0 == was).map(|s| s.1);
        assert_eq!(leads, lies.collect(), "{case}: where {was:?} leads");
    }
    let of_the_blend = |e: EdgeId| {
        let mut faces = out.edge(e).unwrap().fins().map(|f| f.face);
        faces.any(|f| {
            let from = changes.faces.origins(f);
            from.is_some_and(|from| {
                from.iter()
                    .any(|o| matches!(o, Origin::Edge(_) | Origin::Vertex(_)))
            })
        })
    };
    for was in b.edges().map(scx_brep::Edge::id) {
        if picked.contains(&was) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = b.edge(was).unwrap().shape() else {
            continue;
        };
        let on = |p: &Point3| {
            let foot = curve.invert(*p, Some(interval));
            foot.is_ok_and(|foot| curve.foot_within(interval, *p, foot).distance < 1e-6)
        };
        let leads = changes.edges.kept(was);
        for now in out.edges().map(scx_brep::Edge::id) {
            let at = along(out, now);
            let lies = !at.is_empty() && at.iter().all(on);
            if lies && !leads.contains(&now) && of_the_blend(now) {
                continue;
            }
            assert_eq!(
                leads.contains(&now),
                lies,
                "{case}: {was:?} to {now:?}, which comes from {:?}, {at:?}",
                changes.edges.origins(now)
            );
        }
    }
}

/// One Boolean, its history with it.
fn boolean(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> (Brep, Changes) {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = scx_boolean::boolean(a, b, op, &mut cx).unwrap();
    (done.body, done.changes)
}

fn chamfered(case: &str, b: &Brep, picks: Vec<EdgeId>, d: f64, proofs: Proofs) -> Blended {
    blended(case, b, &[chamfer_ask(picks, d)], proofs)
}

/// The upper pieces chamfered and then the lower ones, or the other way round: each step tells the truth,
/// and so do the two as one.
#[test]
fn two_blends_in_turn_lead_each_piece_to_what_is_left_of_it() {
    for (first, seam) in [(false, SEAMS[0]), (true, SEAMS[1])] {
        let body = bored(&[20.0], seam);
        let body = if first {
            right_first(&body, 20.0)
        } else {
            body
        };
        for (heights, proofs) in [[15.0, 0.0], [0.0, 15.0]]
            .into_iter()
            .flat_map(|h| MODES.map(|p| (h, p)))
        {
            let case = format!("{first} seam {seam} {heights:?} {proofs:?}");
            let on = |b: &Brep, z: f64| [8.0, 47.0].map(|x| edge_at(b, [x, 0.0, z])).to_vec();
            let [z, then] = heights;
            let picks = on(&body, z);
            let one = chamfered(&case, &body, picks.clone(), 7.2, proofs).done;
            as_they_lie(&case, &body, &one.body, &one.changes, &picks);
            let again = on(&one.body, then);
            let two = chamfered(&case, &one.body, again.clone(), 7.2, proofs).done;
            as_they_lie(&case, &one.body, &two.body, &two.changes, &again);
            let both = one.changes.then(two.changes, &two.body, |o| o);
            let picks: Vec<EdgeId> = picks.into_iter().chain(on(&body, then)).collect();
            as_they_lie(&case, &body, &two.body, &both, &picks);
            assert!(both.faces.merged.is_empty() && both.faces.split.is_empty());
        }
    }
}

/// After the blend the front's two pieces are made one, by a block set into the bore's lower part: now
/// both lead to the one face, and that is a merge. And after it the left piece is cut away with all
/// beside it: it leads to nothing, and the right one to itself.
#[test]
fn pieces_joined_later_lead_to_one_face_and_one_cut_away_to_none() {
    for (seam, proofs) in SEAMS.into_iter().flat_map(|s| MODES.map(|p| (s, p))) {
        let case = format!("seam {seam} {proofs:?}");
        let body = bored(&[20.0], seam);
        let picks = pieces(&body);
        let done = chamfered(&case, &body, picks.clone(), 8.0, proofs).done;
        let [left, right] = [8.0, 47.0].map(|x| face_at(&body, [x, 0.0, 3.0]));

        let filled = block([12.0, 0.0, 0.0], [16.0, 9.0, 5.0]);
        let (out, joined) = boolean(&done.body, &filled, BooleanOp::Union, proofs);
        let both = done.changes.clone().then(joined, &out, |o| o);
        let front = face_at(&out, [20.0, 0.0, 2.5]);
        assert_eq!(both.faces.kept(left), [front], "{case}");
        assert_eq!(both.faces.kept(right), [front], "{case}");
        let mut merged = both.faces.merged.iter();
        let group = merged.next().unwrap();
        // a piece with a new name is told as the origin of what was taken in, and the block's own front too
        let own = [group.survivor].into_iter().chain(group.absorbed.clone());
        let mut of: Vec<Origin> = own.map(Origin::Face).collect();
        let tool = |o: &&Origin| matches!(o, Origin::Operand(..));
        of.extend(group.taken.iter().filter(|o| !tool(o)));
        of.sort_unstable();
        let mut want = [left, right].map(Origin::Face);
        want.sort_unstable();
        assert_eq!(of, want, "{case}");

        let away = block([-10.0, -10.0, -10.0], [30.0, 50.0, 40.0]);
        let (out, cut_off) = boolean(&done.body, &away, BooleanOp::Subtract, proofs);
        let both = done.changes.then(cut_off, &out, |o| o);
        as_they_lie(&case, &body, &out, &both, &picks);
        assert!(both.faces.kept(left).is_empty(), "{case}");
        assert_eq!(both.faces.kept(right), [face_at(&out, [47.0, 0.0, 3.0])]);
        let gone = both.edges.kept(edge_at(&body, [8.0, 0.0, 0.0]));
        assert!(gone.is_empty(), "{case}: {gone:?}");
    }
}

/// Other parts: a front piece 1.4 wide left of its bore, a slot beside a bore, a notch from above that ends
/// in the block, and a bore from side to side across the first. One piece picked or all, chamfer and round.
#[test]
fn many_bores_and_other_openings_lead_as_they_lie() {
    let whole = block([0.0; 3], [70.0, 25.0, 15.0]);
    let slot = |x: f64, w: f64, z: f64| block([x, -5.0, z], [w, 12.0, 25.0]);
    let bodies = [
        ("a narrow piece", bored(&[6.0], 0.6)),
        (
            "a slot and a bore",
            cut(&bored(&[20.0], 1.2), &slot(40.0, 9.0, -5.0)),
        ),
        ("a notch from above", cut(&whole, &slot(25.0, 10.0, 6.0))),
        (
            "a notch from above beside a bore",
            cut(&bored(&[15.0], 0.0), &slot(45.0, 10.0, 6.0)),
        ),
        ("a cross bore behind", {
            let on = crate::sc::frame([-5.0, 16.0, 7.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            let tool = crate::sc::with_cx(|cx| {
                let (r, long) = (crate::sc::mm(4.0), crate::sc::mm(90.0));
                scx_make::cylinder(&on, r, long, cx).unwrap().body
            });
            cut(&bored(&[20.0], 0.0), &tool)
        }),
    ];
    for (name, body) in bodies {
        let all = pieces(&body);
        let mut asked: Vec<Vec<EdgeId>> = all.iter().map(|e| vec![*e]).collect();
        asked.push(all.clone());
        for (picks, round) in asked
            .into_iter()
            .flat_map(|a| [false, true].map(|r| (a.clone(), r)))
        {
            for proofs in MODES {
                let case = format!("{name} {picks:?} {round} {proofs:?}");
                let ask: BlendAsk = if round {
                    round_ask(picks.clone(), 8.0)
                } else {
                    chamfer_ask(picks.clone(), 8.0)
                };
                let done = blended(&case, &body, &[ask], proofs).done;
                as_they_lie(&case, &body, &done.body, &done.changes, &picks);
                // a face or an edge with a new name is told of by that one
                for w in &done.report.warnings {
                    let there = match w.entity {
                        Entity::Face(f) => done.body.face(f).is_some(),
                        Entity::Edge(e) => done.body.edge(e).is_some() || picks.contains(&e),
                        Entity::Vertex(v) => done.body.vertex(v).is_some(),
                        _ => true,
                    };
                    assert!(there, "{case}: {w:?}");
                }
            }
        }
    }
}

/// An inside corner that steps, its upper piece rounded first and its lower one then chamfered: that end
/// stands under a block for a while, which no name tells of.
#[test]
fn an_end_on_a_step_leads_as_it_lies() {
    let sector = |[from, to]: [f64; 2], low: f64, top: f64| {
        let on = |angle: f64, far: f64| {
            let t = angle.to_radians();
            [far * scx_num::fmath::cos(t), far * scx_num::fmath::sin(t)]
        };
        let outline = [
            [0.0, 0.0],
            on(from, 30.0),
            on(0.5 * (from + to), 40.0),
            on(to, 30.0),
        ];
        extrude_xy(polygon(&outline), vec![], low, top)
    };
    let stock = extrude_xy(rect([-60.0; 2], [60.0; 2]), vec![], 0.0, 21.0);
    for (narrow, proofs) in [[7.0, 90.0], [0.0, 60.0]]
        .into_iter()
        .flat_map(|n| MODES.map(|p| (n, p)))
    {
        let case = format!("{narrow:?} {proofs:?}");
        let hole = union(&sector([0.0, 90.0], 0.0, 9.0), &sector(narrow, 9.0, 21.0));
        let body = cut(&stock, &hole);
        let [low, high] = [4.5, 15.0].map(|z| edge_at(&body, [0.0, 0.0, z]));
        let one = blended(&case, &body, &[round_ask(vec![high], 5.0)], proofs).done;
        as_they_lie(&case, &body, &one.body, &one.changes, &[high]);
        let pick = edge_at(&one.body, [0.0, 0.0, 4.5]);
        let two = chamfered(&case, &one.body, vec![pick], 5.0, proofs).done;
        as_they_lie(&case, &one.body, &two.body, &two.changes, &[pick]);
        let both = one.changes.then(two.changes, &two.body, |o| o);
        as_they_lie(&case, &body, &two.body, &both, &[low, high]);
    }
}

/// The points inside a face are the same for a caller that pays for them, who pays by the uses of its rim
/// and is told nothing after the grant is spent.
#[test]
fn points_inside_a_face_are_paid_for_by_its_rim() {
    let work = |holes: &[f64]| {
        let body = bored(holes, 0.0);
        let top = face_at(&body, [35.0, 20.0, 15.0]);
        let record = body.face(top).unwrap().record();
        let paid = |grant: u64| {
            let mut left = grant;
            let got = record.inner_uvs_by(|n| {
                left = left.checked_sub(n).ok_or(())?;
                Ok::<(), ()>(())
            });
            got.map(|uvs| (uvs, grant - left))
        };
        let (uvs, spent) = paid(u64::MAX).unwrap();
        assert_eq!(uvs, record.inner_uvs());
        assert_eq!(paid(spent), Ok((uvs, spent)));
        assert_eq!(paid(spent - 1), Err(()));
        (spent, body.face(top).unwrap().uses().count() as u64)
    };
    let ((few, short), (many, long)) = (work(&[8.0]), work(&[8.0, 20.0, 32.0, 44.0, 56.0]));
    assert!(long > short);
    assert_eq!(few * long, many * short);
}
