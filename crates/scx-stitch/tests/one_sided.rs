// Written for solidcorex. Apache-2.0.
//! Sheets joined in a ring with half a turn in it (issue 4480): which joint stays open with
//! [`OneSided::LeaveOpen`], and what is said of a ring that is closed with [`OneSided::Sew`].
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Finding, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{
    Left, OneSided, Seam, StitchError, Stitched, Want, Wanted, gather, open_edges, sew, sew_within,
    stitch, stitch_along, stitch_within,
};
use scx_surface::Surface;
use scx_testkit::bodies::made;

use common::{explode, regions};

type Rung = [Point3; 2];

const OPEN: Wanted = Want::Sheets.one_sided(OneSided::LeaveOpen);

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    within(u64::MAX, &Stop::new(), f)
}

fn within<T>(budget: u64, stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    under(Proofs::default(), budget, stop, f)
}

fn under<T>(proofs: Proofs, budget: u64, stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new().with_budget(budget).with_proofs(proofs);
    let doc = Document::default();
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace))
}

/// The bilinear sheet from the segment `a` to the segment `b`.
fn patch(a: Rung, b: Rung) -> Brep {
    let net = [a[0], b[0], a[1], b[1]].map(|p| [p.x, p.y, p.z]).to_vec();
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(knots(), knots(), Net::new(2, 2, net).unwrap(), None).unwrap();
    let loops = box_loops(&s.domain()).unwrap();
    let on = Surface::Nurbs(Arc::new(s.clone()));
    iso_sheet(
        &on,
        &s,
        loops,
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

/// Rung `k` of `n` about a circle of radius 10, `long` long, turned `half` half turns over the
/// whole ring.
fn rung(k: usize, n: usize, half: f64, long: f64) -> Rung {
    let t = 2.0 * PI * k as f64 / n as f64;
    let (s, c) = fmath::sin_cos(t);
    let (sh, ch) = fmath::sin_cos(half * t / 2.0);
    let m = Point3::new(10.0 * c, 10.0 * s, 0.0);
    let d = Vec3::new(ch * c, ch * s, sh) * (long / 2.0);
    [m - d, m + d]
}

/// The rungs of a ring, the last the first again, turned end for end after half a turn. Rung `k`
/// is `long(k)` long.
fn rungs(n: usize, half: f64, long: impl Fn(usize) -> f64) -> Vec<Rung> {
    (0..=n).map(|k| rung(k, n, half, long(k % n))).collect()
}

/// A sheet between each two rungs that follow each other.
fn sheets(rungs: &[Rung]) -> Vec<Brep> {
    rungs.windows(2).map(|r| patch(r[0], r[1])).collect()
}

/// A band of `n` sheets whose joints are all alike.
fn band(n: usize, half: f64) -> Vec<Brep> {
    sheets(&rungs(n, half, |_| 4.0))
}

fn run(sheets: &[Brep], want: impl Into<Wanted>) -> Result<Stitched, StitchError> {
    let refs: Vec<&Brep> = sheets.iter().collect();
    with_cx(|cx| stitch(&refs, want, cx))
}

fn middle(r: Rung) -> Point3 {
    r[0] + (r[1] - r[0]) * 0.5
}

/// The middle of a straight edge.
fn at(b: &Brep, e: EdgeId) -> Point3 {
    middle(
        b.edge(e)
            .unwrap()
            .ends()
            .map(|v| b.vertex(v).unwrap().point()),
    )
}

/// The places of the joints named as left open, each of whose two edges is open and there.
fn left_at(s: &Stitched) -> Vec<Point3> {
    places(&s.done.body, &s.report.left)
}

fn places(b: &Brep, left: &[Left]) -> Vec<Point3> {
    let open = open_edges(b);
    left.iter()
        .map(|l| {
            let Left::OneSided { edge, with } = *l else {
                panic!("{l:?}")
            };
            assert!(edge < with && open.contains(&edge) && open.contains(&with));
            assert!(at(b, edge).distance(at(b, with)) < 0.01);
            at(b, edge)
        })
        .collect()
}

/// The one place in `places`.
fn one(places: &[Point3]) -> Point3 {
    assert_eq!(places.len(), 1, "{places:?}");
    places[0]
}

/// What the full check finds, by name, and how often.
fn found(b: &Brep) -> Vec<String> {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    let name = |f: &Finding| {
        format!("{f:?}")
            .split([' ', '('])
            .next()
            .unwrap()
            .to_owned()
    };
    found.list.iter().map(name).collect()
}

/// The sheet facing the other way.
fn over(s: &Brep) -> Brep {
    let doc = Document::default();
    let mut d = s.edit();
    d.reverse_sheet(&doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// With half a turn one joint stays open, its ends apart, and is named; with a whole turn, or
/// none, the band is sewn whole. Stitched again as it is, the open joint is found and left again.
#[test]
fn a_band_with_half_a_turn_keeps_one_joint_open() {
    for n in [3, 4, 7] {
        let s = run(&band(n, 1.0), OPEN).unwrap();
        let b = &s.done.body;
        let place = one(&left_at(&s));
        assert_eq!(
            (b.vertices().count(), open_edges(b).len()),
            (2 * n + 2, 2 * n + 2)
        );
        assert_eq!(s.report.joined.len(), n - 1);
        // What the check says of two open edges in one place: their ends are too close.
        assert_eq!(found(b), ["VerticesWithinCoincidence"; 2], "{n}");

        let again = with_cx(|cx| stitch(&[b], OPEN, cx)).unwrap();
        assert!(one(&left_at(&again)).distance(place) < 1e-9);
        assert_eq!(again.done.body.vertices().count(), 2 * n + 2);
        let sewn = with_cx(|cx| sew(b, OPEN, cx)).unwrap();
        assert!(one(&places(&sewn.done.body, &sewn.report.left)).distance(place) < 1e-9);

        for half in [0.0, 2.0] {
            let s = run(&band(n, half), OPEN).unwrap();
            assert_eq!((&s.report.left[..], s.report.joined.len()), (&[][..], n));
            assert_eq!(found(&s.done.body), [""; 0]);
        }
    }
}

/// The joint that stays open is the same for every order of the sheets and whichever way each
/// faces, with joints that are all alike.
#[test]
fn neither_the_order_of_the_sheets_nor_their_sides_choose_the_joint() {
    let orders = |n: usize| -> Vec<Vec<usize>> {
        let mut all = vec![vec![]];
        for k in 0..n {
            all = all
                .iter()
                .flat_map(|o: &Vec<usize>| {
                    (0..=o.len()).map(move |i| {
                        let mut o = o.clone();
                        o.insert(i, k);
                        o
                    })
                })
                .collect();
        }
        all
    };
    for n in [3, 4] {
        let band = band(n, 1.0);
        let want = one(&left_at(&run(&band, OPEN).unwrap()));
        for order in orders(n) {
            for turned in 0..1usize << n {
                let sheets: Vec<Brep> = order
                    .iter()
                    .map(|&k| {
                        if turned >> k & 1 == 1 {
                            over(&band[k])
                        } else {
                            band[k].clone()
                        }
                    })
                    .collect();
                let got = one(&left_at(&run(&sheets, OPEN).unwrap()));
                assert!(got.distance(want) < 1e-9, "{order:?} turned {turned:b}");
            }
        }
    }
}

/// The shortest of joints as far apart stays open, and of two as long the one with the wider gap,
/// wherever the band lies.
#[test]
fn the_shortest_or_the_widest_joint_stays_open_wherever_the_band_lies() {
    let n = 7;
    let axis = Vec3::new(1.0, 2.0, -0.5);
    let frame = Frame::new(Point3::new(31.0, -12.0, 5.0), axis, Vec3::X).unwrap();
    let [x, y, z] = [*frame.x(), *frame.y(), *frame.z()];
    let moved = |p: Point3| frame.origin() + x * p.x + y * p.y + z * p.z;
    for which in 0..n {
        let short = rungs(n, 1.0, |k| if k == which { 3.5 } else { 4.0 });
        // The end rung of one sheet moved off the other's by 0.004, the others by 0.001 to 0.002.
        let apart: Vec<[Rung; 2]> = rungs(n, 1.0, |_| 4.0)
            .windows(2)
            .enumerate()
            .map(|(k, r)| {
                let off = if k == which {
                    0.004
                } else {
                    0.001 + 0.0001 * k as f64
                };
                [r[0].map(|p| p + Vec3::Z * off), r[1]]
            })
            .collect();
        for turned in [false, true] {
            let to = |r: Rung| if turned { r.map(moved) } else { r };
            let all: Vec<Rung> = short.iter().map(|&r| to(r)).collect();
            let got = one(&left_at(&run(&sheets(&all), OPEN).unwrap()));
            assert!(got.distance(middle(all[which])) < 1e-9, "shortest {which}");

            let all: Vec<Brep> = apart.iter().map(|&[a, b]| patch(to(a), to(b))).collect();
            let refs: Vec<&Brep> = all.iter().collect();
            let gap = Length::from_mm(0.01);
            let s = with_cx(|cx| stitch_within(&refs, gap, OPEN, cx)).unwrap();
            let got = one(&left_at(&s));
            assert!(
                got.distance(middle(to(apart[which][0]))) < 0.01,
                "widest {which}"
            );
        }
    }
}

/// Two rings with a sheet in common: one joint stays open for each that has half a turn.
#[test]
fn rings_that_share_a_sheet_are_told_apart() {
    for (first, second) in [(true, true), (true, false), (false, true), (false, false)] {
        let mut ring = rungs(4, 1.0, |_| 4.0);
        if !first {
            ring[4] = ring[0];
        }
        // The other ring runs from one side of the first sheet over its top to the other side.
        let [a, b] = [ring[0], ring[1]];
        let (from, mut to) = ([a[0], b[0]], [a[1], b[1]]);
        if second {
            to.reverse();
        }
        let mid = |up: f64, t: f64| [0, 1].map(|i| from[i] + (to[i] - from[i]) * t + Vec3::Z * up);
        let mut all = sheets(&ring);
        all.extend(sheets(&[from, mid(6.0, 0.1), mid(7.0, 0.8), to]));
        let s = run(&all, OPEN).unwrap();
        let open = usize::from(first) + usize::from(second);
        assert_eq!(left_at(&s).len(), open, "{first} {second}");
        assert_eq!(s.report.joined.len(), 8 - open, "{first} {second}");
    }
}

/// A sheet that only hangs on the ring, and one beside it, are joined or left as they would be.
#[test]
fn an_ordinary_sheet_beside_a_ring_is_joined() {
    let ring = rungs(7, 1.0, |_| 4.0);
    let side = [ring[2][1], ring[3][1]];
    let flap = patch(side, side.map(|p| p + Vec3::new(3.0, 2.0, 6.0)));
    let far = patch(
        side.map(|p| p + Vec3::Z * 50.0),
        side.map(|p| p + Vec3::Z * 55.0),
    );
    let mut all = sheets(&ring);
    all.extend([flap, far]);
    let s = run(&all, OPEN).unwrap();
    one(&left_at(&s));
    assert_eq!(s.report.joined.len(), 7);
}

/// A joint of two edges on one side and one on the other stays open as a whole, and the long edge
/// is not cut for it. Where the joint is made it is cut as ever.
#[test]
fn a_joint_of_two_edges_stays_open_as_a_whole() {
    for which in 0..3 {
        let ring = rungs(3, 1.0, |k| if k == which { 3.5 } else { 4.0 });
        let halves = |r: Rung| [[r[0], middle(r)], [middle(r), r[1]]];
        let [a, b] = [halves(ring[0]), halves(ring[1])];
        let split = run(&[patch(a[0], b[0]), patch(a[1], b[1])], Want::Sheets).unwrap();
        let all = [
            split.done.body,
            patch(ring[1], ring[2]),
            patch(ring[2], ring[3]),
        ];
        let s = run(&all, OPEN).unwrap();
        let halved = usize::from(which != 2);
        assert_eq!(s.report.left.len(), 1 + halved, "{which}");
        let all_at = left_at_any(&s);
        for p in &all_at {
            assert!(p.distance(middle(ring[which])) < 1.01, "{which}: {p:?}");
        }
        // Rungs 0 and 1 are the two that are halved on one side.
        assert_eq!(s.report.split.len(), 2 - halved, "{which}");
    }
}

/// As [`left_at`], for two edges of which one is a part of the other.
fn left_at_any(s: &Stitched) -> Vec<Point3> {
    let (b, open) = (&s.done.body, open_edges(&s.done.body));
    let one = |l: &Left| {
        let Left::OneSided { edge, with } = *l else {
            panic!("{l:?}")
        };
        assert!(open.contains(&edge) && open.contains(&with));
        [at(b, edge), at(b, with)]
    };
    s.report.left.iter().flat_map(one).collect()
}

/// A rib on one joint of the band makes it an edge of three sheets, which says nothing: no ring
/// closes one-sided, and every joint is made.
#[test]
fn an_edge_of_three_sheets_has_no_say() {
    let ring = rungs(10, 1.0, |_| 4.0);
    let mut all = sheets(&ring);
    all.push(patch(
        ring[3],
        ring[3].map(|p| p + Vec3::new(1.0, 2.0, 3.0)),
    ));
    let s = run(&all, OPEN).unwrap();
    assert_eq!((s.report.left.len(), s.report.joined.len()), (0, 10));
}

/// A rib on part of the joint that stays open: the three sheets are one edge along it, as with
/// [`OneSided::Sew`], and each free part of the joint stays open beside it.
#[test]
fn a_rib_on_part_of_the_open_joint_is_joined() {
    for (from, to, free) in [(0.0, 0.5, 1), (0.5, 1.0, 1), (0.25, 0.75, 2)] {
        // The joint at rung 3 is the shortest.
        let ring = rungs(10, 1.0, |k| if k == 3 { 3.0 } else { 4.0 });
        let on = |t: f64| ring[3][0] + (ring[3][1] - ring[3][0]) * t;
        let foot = [on(from), on(to)];
        let rib = patch(foot, foot.map(|p| p + Vec3::new(1.0, 2.0, 3.0)));
        for first in [false, true] {
            let mut all = sheets(&ring);
            all.insert(if first { 0 } else { all.len() }, rib.clone());
            let what = format!("{from} to {to}, rib first: {first}");
            let of_three = |s: &Stitched| {
                let b = &s.done.body;
                let on_it: Vec<Point3> = b
                    .edges()
                    .filter(|e| e.fins().len() == 3)
                    .map(|e| at(b, e.id()))
                    .collect();
                one(&on_it)
            };
            let sewn = run(&all, Want::Sheets.one_sided(OneSided::Sew)).unwrap();
            assert!(of_three(&sewn).distance(middle(foot)) < 1e-9, "{what}");

            let s = run(&all, OPEN).unwrap();
            assert!(of_three(&s).distance(middle(foot)) < 1e-9, "{what}");
            assert_eq!(s.report.left.len(), free, "{what}: {:?}", s.report.left);
            assert!(
                s.report
                    .left
                    .iter()
                    .all(|l| matches!(l, Left::OneSided { .. }))
            );
            let mut left = left_at(&s);
            left.sort_by(|p, q| p.distance(on(0.0)).total_cmp(&q.distance(on(0.0))));
            let parts = [(0.0, from), (to, 1.0)];
            let want = parts.into_iter().filter(|(a, b)| a < b);
            for (got, (a, b)) in left.iter().zip(want) {
                assert!(
                    got.distance(middle([on(a), on(b)])) < 1e-9,
                    "{what}: {left:?}"
                );
            }

            let again = with_cx(|cx| stitch(&[&s.done.body], OPEN, cx)).unwrap();
            assert_eq!(again.report.left.len(), free, "{what}");
            let count =
                |s: &Stitched| (s.done.body.edges().count(), s.done.body.vertices().count());
            assert_eq!(count(&again), count(&s), "{what}");
        }
    }
}

/// Along given seams, and for one body's loose pieces, the same joint stays open.
#[test]
fn every_way_to_stitch_takes_the_option() {
    let ring = rungs(4, 1.0, |k| if k == 2 { 3.5 } else { 4.0 });
    let all = sheets(&ring);
    let refs: Vec<&Brep> = all.iter().collect();
    let gap = Length::from_mm(1e-4);
    let loose = with_cx(|cx| gather(&refs, cx)).unwrap().body;
    let is = |b: &Brep, left: &[Left]| one(&places(b, left)).distance(middle(ring[2])) < 1e-9;
    for s in [
        with_cx(|cx| sew(&loose, OPEN, cx)).unwrap(),
        with_cx(|cx| sew_within(&loose, gap, OPEN, cx)).unwrap(),
    ] {
        assert!(is(&s.done.body, &s.report.left));
    }
    // A seam's edges run the same way. So the last sheet is two patches, the second turned end for
    // end, and its last edge runs as the first rung does.
    let half_way = [0, 1].map(|i| middle([ring[3][i], ring[4][i]]));
    let back = |[p, q]: Rung| [q, p];
    let last = [
        patch(ring[3], half_way),
        patch(back(half_way), back(ring[4])),
    ];
    let mut all = all.clone();
    all[3] = run(&last, Want::Sheets).unwrap().done.body;
    let refs: Vec<&Brep> = all.iter().collect();
    let on = |k: usize, r: Rung| {
        let mut ids = all[k].edges().map(scx_brep::Edge::id);
        ids.find(|&e| at(&all[k], e).distance(middle(r)) < 1e-9)
            .unwrap()
    };
    let seam = |k: usize| {
        let next = (k + 1) % 4;
        Seam {
            sheets: [k, next],
            edges: [on(k, ring[k + 1]), on(next, ring[next])],
        }
    };
    let along = |seams: &[usize]| {
        let seams: Vec<Seam> = seams.iter().map(|&k| seam(k)).collect();
        with_cx(|cx| stitch_along(&refs, &seams, gap, OPEN, cx)).unwrap()
    };
    let s = along(&[0, 1, 2, 3]);
    assert!(is(&s.done.body, &s.report.left));
    assert_eq!(s.report.joined.len(), 3);
    // Without one of its seams there is no ring.
    let s = along(&[1, 2, 3]);
    assert_eq!((s.report.left.len(), s.report.joined.len()), (0, 3));
}

/// A call as written before the option is one with [`OneSided::AsBefore`], and every call made again
/// gives the same body, all of it, for the same work.
#[test]
fn the_same_call_gives_the_same_body() {
    let (open, half, whole) = (band(7, 1.0), band(4, 1.0), band(4, 2.0));
    let same = |sheets: &[Brep], a: Wanted, b: Wanted| {
        let (a, b) = (run(sheets, a), run(sheets, b));
        match (a, b) {
            (Ok(a), Ok(b)) => {
                assert!(a.done.body.same_content(&b.done.body));
                assert_eq!(a.report.left, b.report.left);
                assert_eq!(a.done.report.work, b.done.report.work);
            }
            (a, b) => assert_eq!(a.map(|_| ()), b.map(|_| ())),
        }
    };
    for sheets in [&open[..6], &open, &half, &whole] {
        for want in [Want::Sheets, Want::Solid, Want::Closed] {
            same(sheets, want.into(), want.one_sided(OneSided::AsBefore));
            for how in [OneSided::LeaveOpen, OneSided::Sew] {
                same(sheets, want.one_sided(how), want.one_sided(how));
            }
        }
    }
    // A body that is a solid already is no more work with the option.
    let solid = common::cube(0.0, 2.0);
    let as_solid = |how| with_cx(|cx| sew(&solid, Want::Solid.one_sided(how), cx)).unwrap();
    let plain = with_cx(|cx| sew(&solid, Want::Solid, cx)).unwrap();
    for how in [OneSided::AsBefore, OneSided::LeaveOpen, OneSided::Sew] {
        let got = as_solid(how);
        assert!(got.done.body.same_content(&plain.done.body), "{how:?}");
        assert_eq!(got.done.report.work, plain.done.report.work, "{how:?}");
    }
}

/// A ring that is asked for is closed, its faces named and their sides as given; a band with a
/// whole turn is no such set. Without the option the same sheets are refused, or give what they
/// always gave.
#[test]
fn a_one_sided_body_is_there_for_who_asks_for_it() {
    let sewn = Want::Sheets.one_sided(OneSided::Sew);
    for n in [3, 4, 7] {
        let s = run(&band(n, 1.0), sewn).unwrap();
        let b = &s.done.body;
        let faces: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
        assert_eq!(s.report.one_sided, std::slice::from_ref(&faces));
        assert_eq!((s.report.left.len(), s.report.joined.len()), (0, n));
        assert_eq!(found(b), [""; 0]);
        // Given as one sheet it is named as well, and is refused as it always was.
        for got in [
            with_cx(|cx| stitch(&[b], sewn, cx)).unwrap().report,
            with_cx(|cx| sew(b, sewn, cx)).unwrap().report,
        ] {
            assert_eq!(got.one_sided, std::slice::from_ref(&faces));
        }
        for want in [Want::Sheets.into(), OPEN] {
            let e = with_cx(|cx| stitch(&[b], want, cx)).unwrap_err();
            assert_eq!(e.name(), "gathered_both_sides");
        }

        let s = run(&band(n, 2.0), sewn).unwrap();
        assert!(s.report.one_sided.is_empty());
        for want in [Want::Sheets, Want::Closed] {
            for want in [want.into(), want.one_sided(OneSided::AsBefore)] {
                let e = run(&band(n, 1.0), want).unwrap_err();
                assert_eq!(e.name(), "gathered_both_sides");
            }
        }
        for one_sided in [OneSided::AsBefore, OneSided::LeaveOpen, OneSided::Sew] {
            let e = run(&band(n, 1.0), Want::Solid.one_sided(one_sided)).unwrap_err();
            assert_eq!(e.name(), "not_solid");
        }
    }
}

/// How many patches the closed one-sided set has each way round.
const BOTTLE: (usize, usize) = (8, 6);

/// The sheets of a closed one-sided set.
fn bottle() -> Vec<Brep> {
    let (n, m) = BOTTLE;
    let point = |i: usize, j: usize| {
        let (u, v) = (
            2.0 * PI * i as f64 / n as f64,
            2.0 * PI * (j as f64 + 0.5) / m as f64,
        );
        let (sh, ch) = fmath::sin_cos(u / 2.0);
        let (s, s2) = (fmath::sin_cos(v).0, fmath::sin_cos(2.0 * v).0);
        let r = 10.0 + 4.0 * (ch * s - sh * s2);
        let (su, cu) = fmath::sin_cos(u);
        Point3::new(r * cu, r * su, 4.0 * (sh * s + ch * s2))
    };
    (0..n * m)
        .map(|k| {
            let (i, j) = (k / m, k % m);
            patch(
                [point(i, j), point(i, j + 1)],
                [point(i + 1, j), point(i + 1, j + 1)],
            )
        })
        .collect()
}

/// A Klein bottle of 6 by 8 sheets: it has no open edge, and is no solid's boundary. With
/// [`Want::Closed`] it is refused as ever, sewn whole where that is asked for, and otherwise left
/// open along joints that leave it two-sided.
#[test]
fn a_closed_one_sided_set_is_no_solid() {
    let (n, m) = BOTTLE;
    let all = bottle();
    assert_eq!(run(&all, Want::Closed).unwrap_err().name(), "not_solid");

    let s = run(&all, Want::Closed.one_sided(OneSided::Sew)).unwrap();
    assert_eq!(
        s.report.one_sided.iter().map(Vec::len).collect::<Vec<_>>(),
        [n * m]
    );
    assert!(open_edges(&s.done.body).is_empty());

    let s = run(&all, Want::Closed.one_sided(OneSided::LeaveOpen)).unwrap();
    assert!(!s.report.left.is_empty() && s.report.one_sided.is_empty());
    assert_eq!(s.report.joined.len() + s.report.left.len(), 2 * n * m);
    assert_eq!(open_edges(&s.done.body).len(), 2 * s.report.left.len());
    let again = with_cx(|cx| stitch(&[&s.done.body], OPEN, cx)).unwrap();
    assert_eq!(again.report.left.len(), s.report.left.len());
}

/// Two boxes that stand flush, taken apart into their faces, come back as two solids whatever is asked of a
/// ring. Beside a closed one-sided set the joints that close it stay open as without the boxes, and the line
/// the boxes share stays open with them, as it does beside any open edge.
#[test]
fn flush_boxes_come_back_whatever_is_asked_of_a_ring() {
    let doc = Document::default();
    let boxes: Vec<Brep> = [(100.0, 20.0), (110.0, 10.0)]
        .into_iter()
        .flat_map(|(z, side)| {
            let frame = Frame::new(Point3::new(100.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let size = [side, side, 10.0].map(Length::from_mm);
            explode(&made::block(&frame, size, &doc).unwrap().body, |_| false)
        })
        .collect();
    for ask in [OneSided::AsBefore, OneSided::LeaveOpen, OneSided::Sew] {
        let s = run(&boxes, Want::Closed.one_sided(ask)).unwrap();
        assert_eq!(regions(&s.done.body), (2, 0), "{ask:?}");
        assert!(open_edges(&s.done.body).is_empty(), "{ask:?}");
        assert!(
            s.report.left.is_empty() && s.report.flush.is_none(),
            "{ask:?}"
        );
    }

    let open = Want::Closed.one_sided(OneSided::LeaveOpen);
    let ring = run(&bottle(), open).unwrap();
    let sheets: Vec<Brep> = boxes.into_iter().chain(bottle()).collect();
    let s = run(&sheets, open).unwrap();
    let closers = |s: &Stitched| {
        let all = s.report.left.iter();
        all.filter(|l| matches!(l, Left::OneSided { .. })).count()
    };
    assert!(closers(&ring) > 0);
    assert_eq!(closers(&s), closers(&ring));
    let line = s.report.left.iter();
    assert_eq!(
        line.filter(|l| matches!(l, Left::Ambiguous { .. })).count(),
        8
    );
}

/// The work of both passes is charged: what the stitch used is enough, and with less it ends out of
/// budget. It never leaves another joint open, nor closes the ring. A stop ends it.
#[test]
fn a_stitch_short_of_work_chooses_no_other_joint() {
    // The widest gap is at rung 2, which is not the last in place.
    let ring = rungs(4, 1.0, |_| 4.0);
    let off = |k: usize| Vec3::Z * if k == 2 { 0.004 } else { 0.003 };
    let band: Vec<Brep> = (0..4)
        .map(|k| patch(ring[k].map(|p| p + off(k)), ring[k + 1]))
        .collect();
    let refs: Vec<&Brep> = band.iter().collect();
    let gap = Length::from_mm(0.01);
    let go = |budget, stop: &Stop| within(budget, stop, |cx| stitch_within(&refs, gap, OPEN, cx));
    let all = go(u64::MAX, &Stop::new()).unwrap();
    let used = all.done.report.work;
    let is = |s: &Stitched| one(&left_at(s)).distance(middle(ring[2])) < 0.01;
    assert!(is(&all));
    for limit in (0..40).map(|k| used * k / 40).chain([used - 1]) {
        let e = go(limit, &Stop::new()).unwrap_err();
        assert!(matches!(e, StitchError::Exhausted { .. }), "{limit}: {e:?}");
    }
    for limit in [used, used + 1, 2 * used] {
        assert!(is(&go(limit, &Stop::new()).unwrap()), "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(go(u64::MAX, &stop), Err(StitchError::Cancelled)));
}

/// A band two strips wide: each ring of joints is cut, wherever, and the strips are joined between
/// the cuts. Stitched again it is the same body.
#[test]
fn a_band_of_two_strips_is_left_two_sided() {
    for (n, short) in [(3, 9), (4, 9), (5, 2), (4, 0)] {
        let ring = rungs(n, 1.0, |k| if k == short { 3.5 } else { 4.0 });
        let half = |r: Rung, i: usize| {
            if i == 0 {
                [r[0], middle(r)]
            } else {
                [middle(r), r[1]]
            }
        };
        let all: Vec<Brep> = ring
            .windows(2)
            .flat_map(|r| [0, 1].map(|i| patch(half(r[0], i), half(r[1], i))))
            .collect();
        let s = run(&all, OPEN).unwrap();
        let (b, left) = (&s.done.body, s.report.left.len());
        assert_eq!(s.report.joined.len() + left, 3 * n);
        assert_eq!(open_edges(b).len(), 2 * n + 2 * left);
        let again = with_cx(|cx| stitch(&[b], OPEN, cx)).unwrap();
        assert_eq!(again.report.left.len(), left);
        assert_eq!(again.done.body.vertices().count(), b.vertices().count());
    }
}

/// A sheet that meets a corner of the joint left open goes with the side whose edge it joins,
/// stitched at once or after, in either order.
#[test]
fn a_sheet_at_the_corner_of_an_open_joint_joins_its_side() {
    for which in [0, 3] {
        let ring = rungs(7, 1.0, |k| if k == which { 3.5 } else { 4.0 });
        let band = run(&sheets(&ring), OPEN).unwrap().done.body;
        // along one side of the sheet after the joint, and of the sheet before it
        for (k, i) in [
            (which, 0),
            (which, 1),
            ((which + 6) % 7, 0),
            ((which + 6) % 7, 1),
        ] {
            let side = [ring[k][i], ring[k + 1][i]];
            // away from the band's middle
            let out = [k, k + 1].map(|k| (ring[k][i] - ring[k][1 - i]) * 0.5);
            let flap = patch(side, [side[0] + out[0], side[1] + out[1]]);
            let mut all = sheets(&ring);
            all.push(flap.clone());
            let s = run(&all, OPEN).unwrap();
            assert!(one(&left_at(&s)).distance(middle(ring[which])) < 1e-9);
            assert_eq!(s.report.joined.len(), 7);
            assert_eq!(found(&s.done.body), ["VerticesWithinCoincidence"; 2]);
            for order in [[&band, &flap], [&flap, &band]] {
                let s = with_cx(|cx| stitch(&order, OPEN, cx)).unwrap();
                assert!(one(&left_at(&s)).distance(middle(ring[which])) < 1e-9);
                assert_eq!(
                    (s.done.body.vertices().count(), s.report.joined.len()),
                    (18, 1)
                );
                assert_eq!(found(&s.done.body), ["VerticesWithinCoincidence"; 2]);
            }
        }
    }
}

/// A sheet whose one edge runs along the band past the joint left open. It is joined to the longer
/// of the two sheets it runs along; to the other it would close a one-sided ring as the joint
/// itself does. Its edge is cut once, at the corner of the sheet it is joined to, and the rest of
/// it is named as open beside the other.
#[test]
fn an_edge_that_runs_past_an_open_joint_is_cut_once() {
    for (part, near) in [(0.85, 1), (0.15, 0)] {
        let mut ring = rungs(6, 1.0, |_| 4.0);
        let [a, b] = [ring[1], ring[3]];
        // The band's side runs straight past rung 2, which is the shortest.
        let corner = a[0] + (b[0] - a[0]) * part;
        let far = a[1] + (b[1] - a[1]) * part;
        ring[2] = [corner, corner + (far - corner) * 0.75];
        let out = [a, b].map(|r| r[0] + (r[0] - r[1]) * 0.5);
        let mut all = sheets(&ring);
        all.push(patch([a[0], b[0]], out));
        let s = run(&all, OPEN).unwrap();
        let mut left = left_at(&s);
        left.sort_by(|p, q| p.distance(corner).total_cmp(&q.distance(corner)));
        let short = [a[0], b[0]][near];
        let want = [middle([corner, short]), middle(ring[2])];
        assert_eq!(left.len(), 2, "{part}");
        for (got, want) in left.iter().zip(want) {
            assert!(got.distance(want) < 1e-9, "{part}: {left:?}");
        }
        assert_eq!((s.report.joined.len(), s.report.split.len()), (6, 1));
        let again = with_cx(|cx| stitch(&[&s.done.body], OPEN, cx)).unwrap();
        assert_eq!(again.report.left.len(), 2);
        assert_eq!(
            again.done.body.vertices().count(),
            s.done.body.vertices().count()
        );
    }
}

/// A rib that comes after the band was stitched, on part of the joint left open. Nothing is joined
/// there, as the two edges are the band's own. Every part of the joint stays named, also where the rib's
/// ends cut it.
#[test]
fn a_rib_that_comes_later_leaves_every_part_of_the_joint_named() {
    let ring = rungs(10, 1.0, |k| if k == 3 { 3.0 } else { 4.0 });
    let band = run(&sheets(&ring), OPEN).unwrap().done.body;
    let on = |t: f64| ring[3][0] + (ring[3][1] - ring[3][0]) * t;
    for (from, to) in [(0.0, 0.5), (0.5, 1.0), (0.25, 0.75), (0.0, 1.0)] {
        let foot = [on(from), on(to)];
        let rib = patch(foot, foot.map(|p| p + Vec3::new(1.0, 2.0, 3.0)));
        for order in [[&band, &rib], [&rib, &band]] {
            let s = with_cx(|cx| stitch(&order, OPEN, cx)).unwrap();
            let b = &s.done.body;
            let what = format!("{from} to {to}");
            assert!(s.report.joined.is_empty(), "{what}");
            let named = |l: &&Left| matches!(l, Left::OneSided { .. });
            let named: Vec<Left> = s.report.left.iter().filter(named).cloned().collect();
            let mut got = places(b, &named);
            got.sort_by(|p, q| p.distance(on(0.0)).total_cmp(&q.distance(on(0.0))));
            let parts = [(0.0, from), (from, to), (to, 1.0)].into_iter();
            let want: Vec<Point3> = parts
                .filter(|(a, b)| a < b)
                .map(|(a, b)| on(0.5 * (a + b)))
                .collect();
            assert_eq!(got.len(), want.len(), "{what}: {:?}", s.report.left);
            for (got, want) in got.iter().zip(&want) {
                assert!(got.distance(*want) < 1e-9, "{what}: {got:?}");
            }
            // The band's two edges and the rib's stay open along the rib's foot.
            let open = open_edges(b);
            let here = open
                .iter()
                .filter(|&&e| at(b, e).distance(middle(foot)) < 1e-9);
            assert_eq!(here.count(), 3, "{what}");
        }
    }
}

/// A sheet from the segment `a` to the segment `b`, along which it runs at an uneven speed: a cubic with
/// its controls at the fractions 0, `u`, 2 `u` and 1 of each.
fn uneven(a: Rung, b: Rung, u: f64) -> Brep {
    let net = [0.0, u, 2.0 * u, 1.0]
        .into_iter()
        .flat_map(|t| [a, b].map(|r| r[0] + (r[1] - r[0]) * t))
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let along = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(along, across, Net::new(4, 2, net).unwrap(), None).unwrap();
    let loops = box_loops(&s.domain()).unwrap();
    let on = Surface::Nurbs(Arc::new(s.clone()));
    let all = &mut Budget::unlimited();
    iso_sheet(&on, &s, loops, true, all, Document::default())
        .unwrap()
        .0
}

/// The uneven band whose joint at rung 0 stays open: its two edges there run against each other, so at
/// speeds of their own at every place but the middle. Its rungs too.
fn uneven_band(u: f64, proofs: Proofs) -> (Brep, Vec<Rung>) {
    let ring = rungs(10, 1.0, |k| if k == 0 { 3.0 } else { 4.0 });
    let all: Vec<Brep> = ring.windows(2).map(|r| uneven(r[0], r[1], u)).collect();
    let refs: Vec<&Brep> = all.iter().collect();
    let s = under(proofs, u64::MAX, &Stop::new(), |cx| stitch(&refs, OPEN, cx)).unwrap();
    assert!(one(&left_at(&s)).distance(middle(ring[0])) < 1e-9, "{u}");
    (s.done.body, ring)
}

/// A joint left open before is named again when a sheet far away comes to it, whatever the speeds of its
/// edges are: nothing was cut.
#[test]
fn a_second_stitch_names_the_same_joint_at_any_speed() {
    for u in [0.02, 0.1, 0.12, 1.0 / 3.0, 0.45] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (band, ring) = uneven_band(u, proofs);
            let [a, b] = [ring[2], ring[3]].map(|r| r.map(|p| p + Vec3::X * 100.0));
            let far = patch(a, b);
            for order in [[&band, &far], [&far, &band]] {
                let s = under(proofs, u64::MAX, &Stop::new(), |cx| {
                    stitch(&order, OPEN, cx)
                });
                let place = one(&left_at(&s.unwrap()));
                assert!(place.distance(middle(ring[0])) < 1e-9, "{u} {proofs:?}");
            }
        }
    }
}

/// A rib that comes later cuts both edges of such a joint, and each part is named once, with the part
/// beside it.
#[test]
fn a_later_cut_of_edges_at_uneven_speeds_names_every_part() {
    for (u, proofs) in [
        (0.02, Proofs::Prove),
        (0.1, Proofs::Prove),
        (0.1, Proofs::Sample),
        (0.45, Proofs::Prove),
    ] {
        let (band, ring) = uneven_band(u, proofs);
        let on = |t: f64| ring[0][0] + (ring[0][1] - ring[0][0]) * t;
        for (from, to) in [(0.0, 0.5), (0.5, 1.0), (0.1, 0.3), (0.05, 0.9), (0.0, 1.0)] {
            let foot = [on(from), on(to)];
            let rib = patch(foot, foot.map(|p| p + Vec3::new(1.0, 2.0, 3.0)));
            for order in [[&band, &rib], [&rib, &band]] {
                let what = format!("{u} {proofs:?}: {from} to {to}");
                let s = under(proofs, u64::MAX, &Stop::new(), |cx| {
                    stitch(&order, OPEN, cx)
                })
                .unwrap();
                let named = |l: &&Left| matches!(l, Left::OneSided { .. });
                let named: Vec<Left> = s.report.left.iter().filter(named).cloned().collect();
                let mut got = places(&s.done.body, &named);
                got.sort_by(|p, q| p.distance(on(0.0)).total_cmp(&q.distance(on(0.0))));
                let want: Vec<Point3> = [(0.0, from), (from, to), (to, 1.0)]
                    .into_iter()
                    .filter(|(a, b)| a < b)
                    .map(|(a, b)| on(0.5 * (a + b)))
                    .collect();
                assert_eq!(got.len(), want.len(), "{what}: {:?}", s.report.left);
                for (got, want) in got.iter().zip(&want) {
                    assert!(got.distance(*want) < 1e-6, "{what}: {got:?}");
                }
            }
        }
    }
}

/// Two sheets come later, each with a corner within the resolution of one edge of the joint alone, at
/// places of their own: three stretches are left, and each pair of parts along one is named.
#[test]
fn edges_cut_at_different_places_are_named_by_what_lies_beside() {
    let ring = rungs(10, 1.0, |_| 4.0);
    // The first and the last sheet are 0.000008 apart at rung 0, along z, which runs across it.
    let up = Vec3::Z * 4e-6;
    for u in [0.1, 1.0 / 3.0] {
        let mut all: Vec<Brep> = ring.windows(2).map(|r| uneven(r[0], r[1], u)).collect();
        all[0] = uneven(ring[0].map(|p| p + up), ring[1], u);
        all[9] = uneven(ring[9], ring[10].map(|p| p - up), u);
        let band = run(&all, OPEN).unwrap();
        assert!(one(&left_at(&band)).distance(middle(ring[0])) < 1e-5);
        let band = band.done.body;
        for (high, low) in [(0.3, 0.6), (0.7, 0.2), (0.5, 0.45)] {
            let corner = |t: f64, way: f64| {
                let p = ring[0][0] + (ring[0][1] - ring[0][0]) * t + Vec3::Z * (9e-6 * way);
                let top = Vec3::new(0.5, 1.0, 2.0 * way);
                patch(
                    [p, p + top],
                    [p + Vec3::new(-0.5, 1.0, 2.0 * way), p + top * 2.0],
                )
            };
            let (a, b) = (corner(high, 1.0), corner(low, -1.0));
            for order in [[&band, &a, &b], [&b, &band, &a], [&a, &b, &band]] {
                let s = with_cx(|cx| stitch(&order, OPEN, cx)).unwrap();
                let body = &s.done.body;
                assert_eq!(s.report.split.len(), 2, "{u}: {high} {low}");
                let open = open_edges(body);
                // where an edge lies along the rung, as fractions of it
                let span = |e: EdgeId| {
                    let far = body.edge(e).unwrap().ends().map(|v| {
                        let p = body.vertex(v).unwrap().point();
                        p.distance(ring[0][0]) / 4.0
                    });
                    [far[0].min(far[1]), far[0].max(far[1])]
                };
                let mut got: Vec<[f64; 2]> = Vec::new();
                for l in &s.report.left {
                    let Left::OneSided { edge, with } = *l else {
                        panic!("{l:?}")
                    };
                    assert!(edge < with && open.contains(&edge) && open.contains(&with));
                    let (p, q) = (span(edge), span(with));
                    got.push([p[0].max(q[0]), p[1].min(q[1])]);
                }
                got.sort_by(|p, q| p[0].total_cmp(&q[0]));
                let (x, y) = (high.min(low), high.max(low));
                let want = [[0.0, x], [x, y], [y, 1.0]];
                assert_eq!(got.len(), 3, "{u}: {high} {low}: {got:?}");
                for (got, want) in got.iter().flatten().zip(want.iter().flatten()) {
                    assert!((got - want).abs() < 1e-4, "{u}: {high} {low}: {got}");
                }
            }
        }
    }
}

/// A stitch of a joint left open before that is short of work never leaves the joint out without a word:
/// it says so itself, or an edge whose search ran out of its share is named. A stop at any time is a stop.
#[test]
fn a_second_stitch_short_of_work_says_so() {
    let (band, ring) = uneven_band(0.1, Proofs::Prove);
    let on = |t: f64| ring[0][0] + (ring[0][1] - ring[0][0]) * t;
    let foot = [on(0.1), on(0.3)];
    let rib = patch(foot, foot.map(|p| p + Vec3::new(1.0, 2.0, 3.0)));
    let order = [&band, &rib];
    let first = with_cx(|cx| stitch(&order, OPEN, cx)).unwrap();
    let named = |s: &Stitched| -> Vec<Left> {
        let one = |l: &&Left| matches!(l, Left::OneSided { .. });
        s.report.left.iter().filter(one).cloned().collect()
    };
    assert_eq!(named(&first).len(), 3);
    let work = first.done.report.work;
    for grant in (0..64).map(|k| work * k / 64).chain([work - 1, work]) {
        match within(grant, &Stop::new(), |cx| stitch(&order, OPEN, cx)) {
            Err(StitchError::Exhausted { .. }) => {}
            Ok(s) => {
                let spent = |l: &Left| matches!(l, Left::Undecided { spent: Some(_), .. });
                let told = s.report.left.iter().any(spent);
                assert!(
                    told || named(&s) == named(&first),
                    "{grant}: {:?}",
                    s.report.left
                );
            }
            Err(e) => panic!("{grant}: {e:?}"),
        }
    }
    let stop = Stop::new();
    stop.set();
    let stopped = within(u64::MAX, &stop, |cx| stitch(&order, OPEN, cx));
    assert!(matches!(stopped, Err(StitchError::Cancelled)));
    for wait in 0..40 {
        let stop = Stop::new();
        let made = std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(std::time::Duration::from_micros(50 * wait));
                stop.set();
            });
            within(u64::MAX, &stop, |cx| stitch(&order, OPEN, cx))
        });
        match made {
            Ok(s) => assert_eq!(s.report.left, first.report.left),
            Err(e) => assert!(matches!(e, StitchError::Cancelled), "{e:?}"),
        }
    }
}

/// Beside a closed one-sided set that is asked for, every other set that closes is a solid: beside a
/// solid that was given, and with [`Want::EachClosed`]. [`Want::Closed`] takes all or none.
#[test]
fn what_closes_beside_a_one_sided_set_is_a_solid() {
    let (n, m) = BOTTLE;
    let solid = common::cube(50.0, 2.0);
    let faces = explode(&common::cube(70.0, 2.0), |_| false);
    let closed = Want::Closed.one_sided(OneSided::Sew);
    let each = Want::EachClosed.one_sided(OneSided::Sew);
    for (given, apart, want, solids) in [
        (true, false, closed, 1),
        (true, true, closed, 2),
        (true, true, each, 2),
        (false, true, closed, 0),
        (false, true, each, 1),
        (false, false, each, 0),
    ] {
        let mut all = bottle();
        if apart {
            all.extend(faces.iter().cloned());
        }
        if given {
            all.insert(3, solid.clone());
        }
        let s = run(&all, want).unwrap();
        let what = format!("given {given}, apart {apart}, {want:?}");
        assert_eq!(regions(&s.done.body).0, solids, "{what}");
        let sets: Vec<usize> = s.report.one_sided.iter().map(Vec::len).collect();
        assert_eq!(sets, [n * m], "{what}");
        assert!(open_edges(&s.done.body).is_empty(), "{what}");
    }
}

/// A solid that is closed already is itself for each that wants a solid, whatever is asked of a ring.
#[test]
fn a_closed_solid_stays_itself_as_saved() {
    let solid = common::cube(0.0, 2.0);
    let gap = Length::from_mm(1e-3);
    for want in [Want::Solid, Want::AsSaved] {
        for how in [OneSided::AsBefore, OneSided::LeaveOpen, OneSided::Sew] {
            let want = want.one_sided(how);
            for s in [
                with_cx(|cx| sew(&solid, want, cx)),
                with_cx(|cx| sew_within(&solid, gap, want, cx)),
            ] {
                assert!(s.unwrap().done.body.same_content(&solid), "{want:?}");
            }
        }
    }
}

/// A sheet between two curves of degree two, each by its three points.
fn bowed(a: [Point3; 3], b: [Point3; 3]) -> Brep {
    let net = (0..3)
        .flat_map(|k| [a[k], b[k]])
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(along, across, Net::new(3, 2, net).unwrap(), None).unwrap();
    let loops = box_loops(&s.domain()).unwrap();
    let on = Surface::Nurbs(Arc::new(s.clone()));
    let all = &mut Budget::unlimited();
    iso_sheet(&on, &s, loops, true, all, Document::default())
        .unwrap()
        .0
}

/// The one curved joint of a ring has the widest gap and stays open. Where that was read by samples the
/// body owes the decision, in one stitch and for loose pieces sewn, and under `Prove` it owes none.
#[test]
fn a_joint_chosen_by_samples_is_owed() {
    let ring = rungs(4, 1.0, |_| 4.0);
    let three = |r: Rung, up: f64, off: f64| {
        [r[0], middle(r) + Vec3::Z * up, r[1]].map(|p| p + Vec3::Z * off)
    };
    // Rung 0 alone is bowed, and the first and the last sheet are 0.003 apart there. At every other rung
    // the two edges are one curve, which is no matter for samples.
    let up = |k: usize| if k.is_multiple_of(4) { 0.8 } else { 0.0 };
    let all: Vec<Brep> = (0..4)
        .map(|k| {
            bowed(
                three(ring[k], up(k), if k == 0 { 0.003 } else { 0.0 }),
                three(ring[k + 1], up(k + 1), 0.0),
            )
        })
        .collect();
    let refs: Vec<&Brep> = all.iter().collect();
    let gap = Length::from_mm(0.01);
    let stop = Stop::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let s = under(proofs, u64::MAX, &stop, |cx| {
            stitch_within(&refs, gap, OPEN, cx)
        })
        .unwrap();
        let loose = with_cx(|cx| gather(&refs, cx)).unwrap().body;
        let t = under(proofs, u64::MAX, &stop, |cx| {
            sew_within(&loose, gap, OPEN, cx)
        })
        .unwrap();
        for (b, left) in [
            (&s.done.body, &s.report.left),
            (&t.done.body, &t.report.left),
        ] {
            assert!(one(&places(b, left)).distance(middle(ring[0])) < 0.01);
            let owed = scx_brep::op::decided(b);
            let n = owed.iter().filter(|x| x.1 == Owed::JoinMatch).count();
            assert_eq!(n > 0, proofs == Proofs::Sample, "{proofs:?}: {owed:?}");
        }
    }
}

/// The same joint stays open far from the origin and under each way to prove.
#[test]
fn far_away_the_same_joint_stays_open() {
    for which in 0..5 {
        for far in [0.0, 2000.0] {
            let to = Vec3::new(far, -far, 0.5 * far);
            let all: Vec<Rung> = rungs(5, 1.0, |k| if k == which { 3.5 } else { 4.0 })
                .into_iter()
                .map(|r| r.map(|p| p + to))
                .collect();
            let sheets = sheets(&all);
            let refs: Vec<&Brep> = sheets.iter().collect();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let s = under(proofs, u64::MAX, &Stop::new(), |cx| stitch(&refs, OPEN, cx));
                let got = one(&left_at(&s.unwrap()));
                assert!(got.distance(middle(all[which])) < 1e-6, "{which}, {far}");
            }
        }
    }
}

/// The work that is charged grows with the number of sheets and hardly faster, in either order, and a
/// stop that comes at any time ends the stitch or comes too late.
#[test]
fn a_long_ring_costs_as_its_length_and_can_be_stopped() {
    let work = |n: usize, back: bool| {
        let mut all = band(n, 1.0);
        if back {
            all.reverse();
        }
        let s = run(&all, OPEN).unwrap();
        one(&left_at(&s));
        s.done.report.work
    };
    for back in [false, true] {
        let (short, long) = (work(40, back), work(160, back));
        assert!(long < 6 * short, "{short} and {long}");
    }
    let all = band(40, 1.0);
    let refs: Vec<&Brep> = all.iter().collect();
    let place = one(&left_at(&run(&all, OPEN).unwrap()));
    for wait in 0..40 {
        let stop = Stop::new();
        let made = std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(std::time::Duration::from_micros(200 * wait));
                stop.set();
            });
            within(u64::MAX, &stop, |cx| stitch(&refs, OPEN, cx))
        });
        match made {
            Ok(s) => assert!(one(&left_at(&s)).distance(place) < 1e-9),
            Err(e) => assert!(matches!(e, StitchError::Cancelled), "{e:?}"),
        }
    }
}
