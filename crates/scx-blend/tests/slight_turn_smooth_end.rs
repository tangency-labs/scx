// Written for solidcorex. Apache-2.0.
//! A round along a chain of walls that turns by a fraction of a degree just where the flat top
//! runs on into a round (row `PF7802`, solidcore #37495). The two rounds are tangent to the top
//! there, and so to each other, and their rib was refused.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend, plan_across_seams};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_boolean::{Tool, split_faces};
use scx_brep::record::UseGeom;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_surface::{Aim, Plane, Surface, pcurve_edge_gap};

use crate::sc::{
    block, common, edge_at, extrude_xy, frame, mm, polygon, round, vertex_at, vol, with_cx,
};

/// A slab 8 high whose front wall turns at `x = -2` to stand `rise` further in at `x = 0`, its
/// top edge there rounded 2: the round starts at the turn.
fn slab(rise: f64) -> Brep {
    let outline = polygon(&[
        [-20.0, 0.0],
        [-2.0, 0.0],
        [0.0, rise],
        [0.0, 15.0],
        [-20.0, 15.0],
    ]);
    let b = extrude_xy(outline, vec![], 0.0, 8.0);
    round(&b, &[edge_at(&b, [0.0, 10.0, 8.0])], 2.0).unwrap()
}

/// The front's whole top edge, picked on its straight part.
fn chain_of(b: &Brep) -> Vec<EdgeId> {
    let edges = tangent_edge_chain(
        b,
        &[edge_at(b, [-10.0, 0.0, 8.0])],
        &[],
        ChainAngles::one(0.17),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges;
    assert_eq!(edges.len(), 3, "the chain");
    edges
}

/// The front's whole top edge rounded `r`. The straight part takes `(1 - pi/4) r^2` a mm in
/// closed form. In the half mm about the corner the walls lean by `rise / 2` and the top by at
/// most 0.13, so the two stand off square by under 0.007, which changes a section by 1.6 %, and
/// the run by under 1 %: 3 % of the half mm's amount holds both.
fn holds(b: &Brep, rise: f64, r: f64, twin: bool) -> Result<(), String> {
    let edges = chain_of(b);
    let case = format!("rise {rise} r {r} twin {twin}");
    let got = round(b, &edges, r).map_err(|e| format!("{case}: {e:?}"))?;
    let taken = |x: f64, length: f64| {
        let within = |b: &Brep| vol(&common(b, &block([x, -2.0, 4.0], [length, 8.0, 5.0])));
        within(b) - within(&got)
    };
    let by_mm = (1.0 - PI / 4.0) * r * r;
    let (along, corner) = (taken(-15.0, 10.0), taken(-2.25, 0.5));
    if !((along - 10.0 * by_mm).abs() < 1e-7 && (corner - 0.5 * by_mm).abs() < 0.03 * 0.5 * by_mm) {
        return Err(format!(
            "{case}: {along} along, {corner} at the corner, {by_mm} by mm"
        ));
    }
    let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    let known = UNDECIDED
        .iter()
        .find(|u| twin && u.0 == rise && u.1 == r)
        .map_or(&[][..], |u| u.2);
    let [first, second, top] = around(&got, r);
    let clean = report.list.is_empty()
        && report.undecided.iter().all(|u| {
            let Undecided::SsiRefused { a, b, .. } = u else {
                return false;
            };
            known.iter().any(|pair| {
                let [f, g] = match pair {
                    Pair::Rounds => [first, second],
                    Pair::TopAndRound => [top, second],
                };
                [f, g] == [*a, *b] || [g, f] == [*a, *b]
            })
        });
    if clean && report.class == Class::Solid {
        Ok(())
    } else {
        Err(format!("{case}: {report:?}").chars().take(420).collect())
    }
}

const ALL: [f64; 4] = [0.02, 0.1, 0.3, 1.0];

/// The slopes and radii the pin builds.
const CASES: [(f64, &[f64]); 7] = [
    (-0.035, &[0.02, 0.1]),
    (-0.0105, &ALL),
    (0.0, &ALL),
    (0.0035, &ALL),
    (0.0105, &ALL),
    (0.035, &[0.02, 0.1]),
    (0.105, &[0.02]),
];

/// Two faces almost tangent to each other beside the vertex where the turn's rib starts.
#[derive(Clone, Copy)]
enum Pair {
    /// The two rounds.
    Rounds,
    /// The top's own round, and the round that runs along it.
    TopAndRound,
}

/// The cases whose NURBS twin the full check does not decide, and the only pairs it may leave
/// open (row `PF8004`): it finds nothing wrong, and the intersector refuses the pair.
const UNDECIDED: [(f64, f64, &[Pair]); 6] = [
    (0.0035, 0.02, &[Pair::Rounds]),
    (0.0105, 0.02, &[Pair::Rounds]),
    (0.0105, 1.0, &[Pair::TopAndRound]),
    (0.035, 0.02, &[Pair::Rounds]),
    (0.035, 0.1, &[Pair::TopAndRound]),
    (0.105, 0.02, &[Pair::Rounds, Pair::TopAndRound]),
];

/// The straight part's round, the round after the turn, and the top's own round.
fn around(b: &Brep, r: f64) -> [FaceId; 3] {
    let has = |f: FaceId, p: Point3| {
        b.face(f)
            .unwrap()
            .uses()
            .any(|u| (u.edge().start().point() - p).length() < 1e-6)
    };
    let sides: Vec<FaceId> = rib(b, -2.0, r).uses().map(|u| u.face().id()).collect();
    let far = Point3::new(-20.0, 0.0, 8.0 - r);
    let (first, second): (Vec<_>, Vec<_>) = sides.into_iter().partition(|&f| has(f, far));
    let [first, second] = [first, second].map(|x| {
        assert_eq!(x.len(), 1, "a rib is between the two rounds");
        x[0]
    });
    // it and the back wall run between the same two corners at `y` 15; it alone meets the rib
    let split = Point3::new(-2.0, r, 8.0);
    let meets_rib = |f: FaceId| {
        b.face(f)
            .unwrap()
            .uses()
            .any(|u| (u.edge().start().point() - split).length() < 1e-4)
    };
    let top = b
        .faces()
        .map(scx_brep::Face::id)
        .find(|&f| f != second && has(f, Point3::new(0.0, 15.0, 6.0)) && meets_rib(f))
        .expect("the top's round");
    [first, second, top]
}

fn every_case(twin: bool) {
    let mut wrong = Vec::new();
    for (rise, radii) in CASES {
        let mut b = slab(rise);
        if twin {
            b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        }
        for &r in radii {
            wrong.extend(holds(&b, rise, r, twin).err());
        }
    }
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

#[test]
fn rounds_meet_at_a_slight_turn_where_the_top_bends() {
    every_case(false);
}

#[test]
fn rounds_meet_at_a_slight_turn_where_the_top_bends_nurbs() {
    every_case(true);
}

/// The edge from the split of the support at `[at, r, 8]` to the walls' edge at `[at, 0, 8 - r]`:
/// the rib of the two rounds.
fn rib(b: &Brep, at: f64, r: f64) -> scx_brep::Edge<'_> {
    let ends = [Point3::new(at, r, 8.0), Point3::new(at, 0.0, 8.0 - r)];
    let near = |e: &scx_brep::Edge<'_>| {
        let [p, q] = [e.start().point(), e.end().point()];
        let off = |a: Point3, b: Point3| (p - a).length().max((q - b).length());
        off(ends[0], ends[1]).min(off(ends[1], ends[0])) < 0.01 * r
    };
    let mut ribs = b.edges().filter(near);
    let rib = ribs.next().expect("a rib");
    assert!(ribs.next().is_none(), "one rib");
    rib
}

/// How finely [`records`] searches a distance.
const WIDTH: f64 = 1e-9;

/// How far the rib stands off each of its two faces as they are kept, read afresh, against what
/// the body says of it: the least and the most it is proved to stand, [`WIDTH`] apart, and what
/// is stated, for each use; and the most either end of an edge at the split's vertex stands from
/// it, with what the vertex says.
#[allow(clippy::type_complexity)]
fn records(b: &Brep, at: f64, r: f64) -> (Vec<([f64; 2], f64)>, (f64, f64)) {
    let rib = rib(b, at, r);
    let EdgeShape::Curve { curve, interval } = rib.shape() else {
        panic!("a rib is a curve");
    };
    let zone = b.resolution().zone().mm();
    let uses = rib
        .uses()
        .map(|u| {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                panic!("a rib's use has a pcurve");
            };
            let kept = match u.face().surface() {
                Surface::Procedural(p) => Surface::Nurbs(std::sync::Arc::new(p.net().clone())),
                s => s.clone(),
            };
            let gap = pcurve_edge_gap(
                &kept,
                pc,
                curve,
                interval,
                Aim::Width(WIDTH),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let stated = u.bound().map_or(0.0, |b| b.acc.length().mm());
            ([gap.lower(), gap.upper()], stated)
        })
        .collect();
    let top = Point3::new(at, r, 8.0);
    let v = [rib.start(), rib.end()]
        .into_iter()
        .min_by(|a, b| {
            let d = |v: &scx_brep::Vertex<'_>| (v.point() - top).length();
            d(a).total_cmp(&d(b))
        })
        .unwrap();
    let mut off = 0.0_f64;
    for e in v.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for (w, t) in [(e.start(), interval.min()), (e.end(), interval.max())] {
            if w.id() == v.id() {
                off = off.max((curve.point(t) - v.point()).length());
            }
        }
    }
    let stated = v.accuracy().map_or(zone, |r| r.acc.length().mm());
    (uses, (off, stated))
}

#[test]
fn the_rib_at_a_slight_turn_says_how_far_it_stands_off_both_rounds() {
    let zone = slab(0.0).resolution().zone().mm();
    // uses that stand off their round by a gap inside the zone, and vertices past it
    let (mut inside, mut past) = (0, 0);
    for twin in [false, true] {
        for (rise, radii) in CASES {
            let mut b = slab(rise);
            if twin {
                b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            }
            for &r in radii {
                let case = format!("rise {rise} r {r} twin {twin}");
                let got = round(&b, &chain_of(&b), r).unwrap();
                let (uses, (off, stated)) = records(&got, -2.0, r);
                assert_eq!(uses.len(), 2, "{case}");
                for ([least, most], stated) in uses {
                    // an evaluation's own rounding, on coordinates up to 20
                    let rounding = 1e-13;
                    // the rib is proved to stand no further than it says, but for the width of
                    // this search; and it does not say less than it is proved to stand at least
                    let holds = most <= stated + WIDTH + rounding;
                    assert!(holds, "{case}: up to {most} off, {stated} said");
                    let short = least > stated + rounding;
                    assert!(!short, "{case}: {least} off at least, {stated} said");
                    assert!(rise == 0.0 || stated > 0.0, "{case}: no record");
                    inside += usize::from(least > 1e-7 && least < zone);
                }
                assert!(off <= stated, "{case}: vertex {off} off, {stated} said");
                past += usize::from(off > zone);
            }
        }
    }
    assert!(inside > 20 && past > 5, "{inside} {past}");
}

/// A slab 8 high whose front turns at `x = -2` by `lean[0]` before and `lean[1]` after, its flat
/// top in two pieces there.
fn split_slab(lean: [f64; 2]) -> Brep {
    let [t0, t1] = lean.map(scx_num::fmath::tan);
    let outline = polygon(&[
        [-20.0, 18.0 * t0],
        [-2.0, 0.0],
        [16.0, 18.0 * t1],
        [16.0, 15.0],
        [-20.0, 15.0],
    ]);
    let b = extrude_xy(outline, vec![], 0.0, 8.0);
    let top: Vec<_> = b
        .faces()
        .filter(|f| f.bounding_box().is_some_and(|x| x.min().z > 7.9))
        .map(scx_brep::Face::id)
        .collect();
    let tool = Surface::Plane(Plane::new(frame(
        [-2.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    with_cx(|cx| {
        split_faces(&b, &top, &[Tool::Surface(&tool)], cx)
            .unwrap()
            .body
    })
}

/// The edges the corner at the walls' turn, `x = -2`, keeps as side edges when `asks` are planned
/// with the crossings of smooth seams read, as the blend plans where a rail crosses one.
fn side_edges(b: &Brep, asks: &[BlendAsk]) -> Vec<EdgeId> {
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let plan = plan_across_seams(b, asks, b.resolution().approx(), budget, stop).unwrap();
    let at = vertex_at(b, [-2.0, 0.0, 8.0]);
    plan.corner(at).expect("a corner").others().to_vec()
}

/// At a turn that is the line's, the split is stepped over.
#[test]
fn the_split_at_a_slight_turn_is_no_side_edge() {
    let b = slab(0.0105);
    let ask = BlendAsk {
        edges: chain_of(&b),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let split = edge_at(&b, [-2.0, 7.0, 8.0]);
    assert!(!side_edges(&b, &[ask]).contains(&split));
}

/// Turns the line on both rounds is not for, their top in two pieces of one plane: two radii
/// 2e-5 and 6e-5 apart, whose rails reach the split that far apart, either side of the corner
/// tolerance (4e-5); and one radius at turns whose rails reach it 3.2e-5 and 7.2e-5 apart. Each
/// is refused as it was before that rib was built, in either order of the picks: the split
/// stays a side edge there.
#[test]
fn other_turns_across_a_split_keep_their_own_route() {
    type Refused = fn(&InsertError) -> bool;
    let near: Refused = |e| matches!(e, InsertError::NearStraight { .. });
    let apart: Refused = |e| matches!(e, InsertError::CornerSolve { .. });
    let trim: Refused = |e| matches!(e, InsertError::Trim { .. });
    for (lean, radii, refused) in [
        ([0.005, 0.005], [1.0, 1.000_02], near),
        ([0.005, 0.005], [1.0, 1.000_06], apart),
        ([0.0, 0.008], [1.0, 1.0], trim),
        ([0.0, 0.012], [1.0, 1.0], trim),
    ] {
        let b = split_slab(lean);
        let at = |x: f64| {
            let t = if x < -2.0 { lean[0] } else { lean[1] };
            edge_at(&b, [x, (x + 2.0).abs() * scx_num::fmath::tan(t), 8.0])
        };
        let ask = |k: usize| BlendAsk {
            edges: vec![at([-10.0, 6.0][k])],
            size: Size::Radius(mm(radii[k])),
            section: Section::Circle,
        };
        let split = edge_at(&b, [-2.0, 7.0, 8.0]);
        for order in [[0, 1], [1, 0]] {
            assert!(
                side_edges(&b, &order.map(ask)).contains(&split),
                "{lean:?} {radii:?} {order:?}: the split is stepped over"
            );
            let e = with_cx(|cx| blend(&b, &order.map(ask), cx).map(|_| ())).unwrap_err();
            assert!(refused(&e), "{lean:?} {radii:?} {order:?}: {e:?}");
        }
    }
}

/// Two radii at the slight turn where the top bends: the rails reach the split 2e-5 or 6e-5
/// apart, either side of the corner tolerance (4e-5), and the line on both rounds is for one
/// radius, so the split stays a side edge at both, in either order of the picks.
#[test]
fn unequal_rounds_where_the_top_bends_keep_the_split_a_side_edge() {
    let b = slab(0.0105);
    let edges = chain_of(&b);
    let first = edge_at(&b, [-10.0, 0.0, 8.0]);
    let rest: Vec<EdgeId> = edges.into_iter().filter(|&e| e != first).collect();
    let split = edge_at(&b, [-2.0, 7.0, 8.0]);
    for apart in [2e-5, 6e-5] {
        let asks = [(vec![first], 1.0), (rest.clone(), 1.0 + apart)].map(|(edges, r)| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        });
        let [a, c] = asks;
        for asks in [[a.clone(), c.clone()], [c, a]] {
            assert!(side_edges(&b, &asks).contains(&split), "{apart}: the split");
            let e = with_cx(|cx| blend(&b, &asks, cx).map(|_| ())).unwrap_err();
            assert!(
                matches!(e, InsertError::ViaSetback { .. }),
                "{apart}: {e:?}"
            );
        }
    }
}
