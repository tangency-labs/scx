// Written for solidcorex. Apache-2.0.
//! A Boolean and a split on a body of two solids that touch and share nothing, as two boxes
//! stitched flush against each other are (row `PF13836`). Each solid is worked on by itself: a cut
//! and an intersection leave the pieces touching, a union joins the solids the tool reaches over an
//! area, and a split divides each. Each of them is then in the space it stands in.
//!
//! All sizes are plain: a 50 x 30 x 12 block at the origin (18000, 4920) and beside it, from
//! x = 50, a 20 x 12 x 12 block (2880, 1248). Volumes and areas are derived by hand at each test.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;

use scx_bodyq::nurbs_twin;
use scx_boolean::{
    BooleanError, BooleanOp, BooleanUnsupported, NoItems, Tool, boolean, boolean_proved, split,
};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Proofs, Removal, Removed, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceSide, Origin, RegionId, compound};
use scx_check::Finding;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::{Kind, generate, made};
use scx_testkit::relations::explode;

const OPS: [BooleanOp; 3] = [BooleanOp::Subtract, BooleanOp::Union, BooleanOp::Intersect];

fn blk(o: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// A cylinder of radius `r` along +x from `o`.
fn rod(o: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::X, Vec3::Y).unwrap();
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    made::cylinder(&f, r, h, &Document::default()).unwrap().body
}

fn both(a: &Brep, b: &Brep) -> Brep {
    compound(&[a, b], &Document::default()).unwrap().0
}

fn pair_with(o: [f64; 3], size: [f64; 3]) -> Brep {
    both(&blk([0.0; 3], [50.0, 30.0, 12.0]), &blk(o, size))
}

fn pair() -> Brep {
    pair_with([50.0, 0.0, 0.0], [20.0, 12.0, 12.0])
}

fn moved(body: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn run(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    settings: &Settings,
    stop: &Stop,
) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    boolean(
        a,
        b,
        op,
        &mut Cx::new(&doc, settings, &mut scratch, stop, &NoTrace),
    )
}

/// The volume and the area.
fn sizes(body: &Brep) -> [f64; 2] {
    let (acc, stop) = (RelAccuracy::new(1e-9).unwrap(), Stop::new());
    let (s, b) = (&mut Scratch::new(), &mut Budget::unlimited());
    [
        scx_mass::volume(body, acc, s, b, &stop).unwrap().value,
        scx_mass::area(body, acc, s, b, &stop).unwrap().value,
    ]
}

fn solids(body: &Brep) -> Vec<RegionId> {
    let solid = body.regions().filter(|r| r.is_solid());
    solid.map(scx_brep::Region::id).collect()
}

/// The whole body has no finding, but for the contact of two pieces where some are `beside` each other.
fn clean(body: &Brep, beside: bool, what: &str) {
    let doc = Document::default();
    let full =
        scx_check::check(body, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    let contact =
        |f: &Finding| matches!(f, Finding::ShellsTouch { .. } | Finding::FacesCross { .. });
    assert!(
        full.list.iter().all(|f| beside && contact(f)) && full.undecided.is_empty(),
        "{what}: {full:?}"
    );
}

/// The body has `count` solids of `want` volume and area together, each without a finding.
fn holds(body: &Brep, count: usize, want: [f64; 2], what: &str) {
    let doc = Document::default();
    let found = solids(body);
    assert_eq!(found.len(), count, "{what}: solids");
    for (got, want) in sizes(body).into_iter().zip(want) {
        assert!((got - want).abs() <= 1e-7 * want, "{what}: {got} vs {want}");
    }
    for r in found {
        let one = body.part(&[r], &doc).unwrap().0;
        let full =
            scx_check::check(&one, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{what}: {full:?}"
        );
    }
}

/// What a cut, a union, an intersection and the tool less the body should hold: solids, volume, area.
type Wanted = [Option<(usize, [f64; 2])>; 4];

/// The three operations and the cut the other way round, in both proof modes, as they are, as
/// splines and turned.
fn all_ways(body: &Brep, tool: &Brep, want: Wanted, what: &str) {
    let turn =
        Affine::rotation(Point3::new(3.0, -2.0, 5.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let net = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
    let forms = [
        ("as it is", body.clone(), tool.clone()),
        ("turned", moved(body, &turn), moved(tool, &turn)),
        ("splines", net(body), net(tool)),
        ("spline tool", body.clone(), net(tool)),
    ];
    let [cut, union, common, rest] = want;
    for (form, body, tool) in &forms {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let asked = [
                (body, tool, BooleanOp::Subtract, cut),
                (body, tool, BooleanOp::Union, union),
                (tool, body, BooleanOp::Union, union),
                (body, tool, BooleanOp::Intersect, common),
                (tool, body, BooleanOp::Intersect, common),
                (tool, body, BooleanOp::Subtract, rest),
            ];
            for (i, (a, b, op, want)) in asked.into_iter().enumerate() {
                let what = format!("{what}, {form}, {proofs:?}, {i} {op:?}");
                let done = run(a, b, op, &settings, &Stop::new())
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                match want {
                    Some((count, want)) => holds(&done.body, count, want, &what),
                    None => assert_eq!(done.body.faces().len(), 0, "{what}"),
                }
                named(a, b, &done, &what);
            }
        }
    }
}

/// Each face of the result is one of `a`'s under its own id, or names the faces it came from.
fn named(a: &Brep, b: &Brep, done: &Done<NoItems>, what: &str) {
    for f in done.body.faces().map(scx_brep::Face::id) {
        if a.face(f).is_some() {
            continue;
        }
        let origins = done.changes.faces.origins(f).unwrap();
        for o in origins {
            let held = match *o {
                Origin::Face(x) => a.face(x).is_some(),
                Origin::Operand(k, Entity::Face(x)) => k.raw() == 1 && b.face(x).is_some(),
                _ => false,
            };
            assert!(held, "{what}: {f} from {o:?}");
        }
    }
    for &f in &done.changes.faces.removed {
        assert!(done.body.face(f).is_none() && a.face(f).is_some(), "{what}");
    }
}

/// A 10 x 4 x 30 bar through both, 5 in each. Of each block it takes 5 x 4 x 12 = 240: 20 + 20 of
/// the top and the underside and 48 of the wall, for two sides of 60 and a back of 48, 80 more.
/// Joined, the wall of 144 is gone from both sides, and the bar stands 13 above and 5 below with a
/// girth of 28: 6168 - 288 + 504. What is left of the bar is 10 x 4 x 13 and 10 x 4 x 5.
#[test]
fn a_bar_through_the_wall() {
    let tool = blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]);
    let want = [
        Some((2, [20400.0, 6328.0])),
        Some((1, [21600.0, 6384.0])),
        Some((2, [480.0, 512.0])),
        Some((2, [720.0, 664.0])),
    ];
    all_ways(&pair(), &tool, want, "bar");
}

/// The same bar where the second block covers the whole side: 20 x 30 x 12 (7200, 2400), a wall
/// of 360.
#[test]
fn a_bar_through_a_wall_both_cover() {
    let body = pair_with([50.0, 0.0, 0.0], [20.0, 30.0, 12.0]);
    let tool = blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]);
    let want = [
        Some((2, [24720.0, 7480.0])),
        Some((1, [25920.0, 7104.0])),
        Some((2, [480.0, 512.0])),
        Some((2, [720.0, 664.0])),
    ];
    all_ways(&body, &tool, want, "whole side");
}

/// A rod of radius 3 along x from -5 to 75, through both lengthwise: 9 pi of each of four ends,
/// 6 pi a length of 70 inside. Its two ends outside are 5 long.
#[test]
fn a_rod_through_both() {
    let tool = rod([-5.0, 6.0, 6.0], 3.0, 80.0);
    let want = [
        Some((2, [20880.0 - 630.0 * PI, 6168.0 + 384.0 * PI])),
        Some((1, [20880.0 + 90.0 * PI, 5880.0 + 60.0 * PI])),
        Some((2, [630.0 * PI, 456.0 * PI])),
        Some((2, [90.0 * PI, 2.0 * (18.0 + 30.0) * PI])),
    ];
    all_ways(&pair(), &tool, want, "rod");
}

/// A blind hole of radius 3 from the far side of the second block, 15 into the first: 35 long, its
/// floor of 9 pi for its mouth in the first block's wall, two mouths in the second.
#[test]
fn a_blind_hole_through_the_wall() {
    let tool = rod([35.0, 6.0, 6.0], 3.0, 40.0);
    let want = [
        Some((2, [20880.0 - 315.0 * PI, 6168.0 + 192.0 * PI])),
        Some((1, [20880.0 + 45.0 * PI, 5880.0 + 30.0 * PI])),
        Some((2, [315.0 * PI, (36.0 + 210.0) * PI])),
        Some((1, [45.0 * PI, 48.0 * PI])),
    ];
    all_ways(&pair(), &tool, want, "blind hole");
}

/// A 10 x 6 x 20 bar that stands in the second block alone, flush with the wall. It lies on the
/// first block over 6 x 12, so a union joins all three.
#[test]
fn a_bar_flush_with_the_wall() {
    let tool = blk([50.0, 2.0, -4.0], [10.0, 6.0, 20.0]);
    let want = [
        Some((2, [20160.0, 6288.0])),
        Some((1, [21360.0, 6136.0])),
        Some((1, [720.0, 504.0])),
        Some((2, [480.0, 2.0 * 120.0 + 256.0])),
    ];
    all_ways(&pair(), &tool, want, "flush bar");
}

/// A 10 x 8 x 12 block in the corner the two make, which only touches them: 8 x 12 on the first
/// and 10 x 12 on the second.
#[test]
fn a_block_that_only_touches_both() {
    let tool = blk([50.0, 12.0, 0.0], [10.0, 8.0, 12.0]);
    let want = [
        Some((2, [20880.0, 6168.0])),
        Some((1, [21840.0, 6040.0])),
        None,
        Some((1, [960.0, 592.0])),
    ];
    all_ways(&pair(), &tool, want, "touching block");
}

/// A 40 x 5 x 5 bar that lies on the first block over 20 x 5 and touches the second along its edge
/// alone: the second stays as it is, with the wall.
#[test]
fn a_union_leaves_a_solid_it_does_not_reach() {
    let tool = blk([30.0, 12.0, 12.0], [40.0, 5.0, 5.0]);
    for (a, b) in [(&pair(), &tool), (&tool, &pair())] {
        let done = run(a, b, BooleanOp::Union, &Settings::new(), &Stop::new()).unwrap();
        holds(&done.body, 2, [21880.0, 6818.0], "one reached");
        named(a, b, &done, "one reached");
    }
}

/// A tool of two 5 mm cubes on either side of the body that reaches neither block: all four stand in
/// the union, and the others leave the body or nothing.
#[test]
fn a_tool_that_reaches_neither() {
    let tool = both(
        &blk([60.0, 20.0, 0.0], [5.0, 5.0, 5.0]),
        &blk([-10.0, -10.0, 0.0], [5.0, 5.0, 5.0]),
    );
    let want = [
        Some((2, [20880.0, 6168.0])),
        Some((4, [21130.0, 6468.0])),
        None,
        Some((2, [250.0, 300.0])),
    ];
    all_ways(&pair(), &tool, want, "beside");
}

/// The second block meets the first along an edge only, and a 10 x 10 x 20 bar takes 5 x 5 x 12 of
/// each there.
#[test]
fn solids_that_touch_along_an_edge() {
    let body = pair_with([50.0, 30.0, 0.0], [20.0, 12.0, 12.0]);
    let tool = blk([45.0, 25.0, -4.0], [10.0, 10.0, 20.0]);
    let want = [
        Some((2, [20280.0, 6068.0])),
        Some((1, [22280.0, 6588.0])),
        Some((2, [600.0, 2.0 * 290.0])),
        None,
    ];
    for (op, want) in OPS.into_iter().zip(want) {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        let (count, want) = want.unwrap();
        holds(&done.body, count, want, "edge");
    }
}

/// The second block meets the first at a corner only, and a 10 mm cube about it takes 5 x 5 x 5 of
/// each.
#[test]
fn solids_that_touch_at_a_corner() {
    let body = pair_with([50.0, 30.0, 12.0], [20.0, 12.0, 12.0]);
    let tool = blk([45.0, 25.0, 7.0], [10.0, 10.0, 10.0]);
    let want = [
        (2, [20630.0, 6168.0]),
        (1, [21630.0, 6468.0]),
        (2, [250.0, 300.0]),
    ];
    for (op, (count, want)) in OPS.into_iter().zip(want) {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        holds(&done.body, count, want, "corner");
    }
}

/// Both operands of two touching solids: the body and its copy moved by (5, 2, 3). They share
/// 45 x 28 x 9, 5 x 10 x 9 and 15 x 10 x 9: 13140.
#[test]
fn both_operands_of_touching_solids() {
    let a = pair();
    let b = both(
        &blk([5.0, 2.0, 3.0], [50.0, 30.0, 12.0]),
        &blk([55.0, 2.0, 3.0], [20.0, 12.0, 12.0]),
    );
    for (op, want) in OPS.into_iter().zip([7740.0, 28620.0, 13140.0]) {
        let done = run(&a, &b, op, &Settings::new(), &Stop::new()).unwrap();
        let [v, _] = sizes(&done.body);
        assert!((v - want).abs() < 1e-7 * want, "{op:?}: {v} vs {want}");
        named(&a, &b, &done, "both");
        if op == BooleanOp::Union {
            assert_eq!(solids(&done.body).len(), 1);
        }
    }
}

/// A plane across the wall, and one along the wall itself: each solid is divided by itself, and the
/// regions named are the result's.
#[test]
fn a_split_across_the_wall() {
    let (doc, body) = (Document::default(), pair());
    let plane = |o: [f64; 3], z: Vec3, x: Vec3| {
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
        Surface::Plane(Plane::new(f))
    };
    let volume = |b: &Brep, r: &[RegionId]| -> f64 {
        r.iter()
            .map(|&r| sizes(&b.part(&[r], &doc).unwrap().0)[0])
            .sum()
    };
    let asked = [
        (plane([0.0, 6.0, 0.0], Vec3::Y, Vec3::X), 2, 15840.0, 5040.0),
        (plane([0.0, 0.0, 4.0], Vec3::Z, Vec3::X), 2, 13920.0, 6960.0),
        (
            plane([50.0, 0.0, 0.0], Vec3::X, Vec3::Y),
            1,
            2880.0,
            18000.0,
        ),
    ];
    for (by, count, front, back) in asked {
        for body in [&body, &nurbs_twin(&body, &[]).unwrap().body] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let sides = split(body, &Tool::Surface(&by), &mut cx).unwrap();
            let made = &sides.done.body;
            assert_eq!([sides.front.len(), sides.back.len()], [count; 2]);
            assert_eq!(solids(made).len(), 2 * count);
            for (r, want) in [(&sides.front, front), (&sides.back, back)] {
                let got = volume(made, r);
                assert!((got - want).abs() < 1e-7 * want, "{got} vs {want}");
            }
        }
    }
}

/// What either operand records as left out is in the result once, as of an operand of one solid.
#[test]
fn a_record_of_what_was_left_out_is_carried_once() {
    let doc = Document::default();
    let noted = |b: &Brep, area: f64| {
        let mut d = b.edit();
        d.note_removed(Removed {
            how: Removal::Collapsed,
            area,
            bound: area * 1e-6,
            owed: None,
        });
        d.finish(&doc).unwrap().0
    };
    let body = noted(&pair(), 1e-3);
    let tool = noted(&blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]), 2e-3);
    for (a, b) in [(&body, &tool), (&tool, &body)] {
        for op in OPS {
            let done = run(a, b, op, &Settings::new(), &Stop::new()).unwrap();
            let mut areas: Vec<f64> = done.body.removed().iter().map(|r| r.area).collect();
            areas.sort_by(f64::total_cmp);
            assert_eq!(areas, [1e-3, 2e-3], "{op:?}");
        }
    }
}

/// The proved call gives the same body.
#[test]
fn the_proved_call_goes_the_same_way() {
    let doc = Document::default();
    let tool = blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]);
    let (done, _) = boolean_proved(
        &pair(),
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    holds(&done.body, 2, [20400.0, 6328.0], "proved");
}

/// A stop and a budget that runs out come out as themselves, the budget's with the caller's limit.
#[test]
fn a_stop_and_a_short_budget_come_out_as_themselves() {
    let (body, tool) = (pair(), blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]));
    for op in OPS {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        let work = done.report.work;
        for limit in [0, 1, work / 4, work / 2, work - 1] {
            let settings = Settings::new().with_budget(limit);
            let got = run(&body, &tool, op, &settings, &Stop::new());
            assert!(
                matches!(got, Err(BooleanError::Exhausted { limit: l }) if l == limit),
                "{op:?} {limit} of {work}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = run(&body, &tool, op, &Settings::new(), &stop);
        assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
    }
}

/// The two blocks given as their faces alone, stitched into one body as a user gets it: nothing of
/// one is shared with the other, and the bar goes through.
#[test]
fn two_blocks_stitched_from_their_faces() {
    let doc = Document::default();
    let faces: Vec<Brep> = [
        blk([0.0; 3], [50.0, 30.0, 12.0]),
        blk([50.0, 0.0, 0.0], [20.0, 12.0, 12.0]),
    ]
    .iter()
    .flat_map(|b| explode(b).unwrap())
    .collect();
    let faces: Vec<&Brep> = faces.iter().collect();
    let body = stitch(&faces, Want::Solid, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    assert_eq!([body.faces().len(), body.vertices().len()], [12, 16]);
    let tool = blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0]);
    let want = [
        (2, [20400.0, 6328.0]),
        (1, [21600.0, 6384.0]),
        (2, [480.0, 512.0]),
    ];
    for (op, (count, want)) in OPS.into_iter().zip(want) {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        holds(&done.body, count, want, "stitched");
    }
}

/// Two 6 x 6 sheets on each other: a block takes 2 x 2 out of the corner of each, and an
/// intersection keeps those. A union is refused by name.
#[test]
fn two_sheets_on_each_other() {
    let doc = Document::default();
    let mut d = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    d.transform(&Affine::uniform_scaling(Point3::ORIGIN, 6.0).unwrap(), &doc)
        .unwrap();
    let one = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let body = both(&one, &one);
    let tool = blk([4.0, 4.0, -1.0], [5.0, 5.0, 2.0]);
    let area = |b: &Brep| {
        let acc = RelAccuracy::new(1e-9).unwrap();
        let (s, b2) = (&mut Scratch::new(), &mut Budget::unlimited());
        scx_mass::area(b, acc, s, b2, &Stop::new()).unwrap().value
    };
    for (op, want) in [(BooleanOp::Subtract, 64.0), (BooleanOp::Intersect, 8.0)] {
        let done = run(&body, &tool, op, &Settings::new(), &Stop::new()).unwrap();
        assert_eq!(done.body.faces().len(), 2);
        let got = area(&done.body);
        assert!((got - want).abs() < 1e-7, "{op:?}: {got}");
    }
    let got = run(
        &body,
        &tool,
        BooleanOp::Union,
        &Settings::new(),
        &Stop::new(),
    );
    assert!(
        matches!(
            got,
            Err(BooleanError::Unsupported(
                BooleanUnsupported::TouchingPieces { .. }
            ))
        ),
        "{got:?}"
    );
}

/// A cube that stands on the floor of a hollow is not taken out of it: a bar through both their
/// touching faces is refused by name, with a face of each.
#[test]
fn a_solid_in_a_hollow_is_refused_by_name() {
    let doc = Document::default();
    let outer = blk([0.0; 3], [30.0, 30.0, 30.0]);
    let hollow = blk([10.0; 3], [10.0, 10.0, 10.0]);
    let settings = Settings::new();
    let made = run(
        &outer,
        &hollow,
        BooleanOp::Subtract,
        &settings,
        &Stop::new(),
    )
    .unwrap();
    let void = (made
        .body
        .regions()
        .find(|r| !r.is_solid() && !r.is_outside()))
    .unwrap()
    .id();
    let mut d = made.body.edit();
    let cube = blk([13.0, 13.0, 10.0], [4.0, 4.0, 4.0]);
    let map = d.append(&cube).unwrap();
    for s in cube.shells().filter(|s| s.region().is_outside()) {
        d.shell_mut(map.shell(s.id()).unwrap()).unwrap().region = void;
    }
    let body = d.finish(&doc).unwrap().0;
    let tool = blk([14.0, 14.0, 5.0], [2.0, 2.0, 7.0]);
    let got = run(&body, &tool, BooleanOp::Subtract, &settings, &Stop::new());
    let Err(BooleanError::Unsupported(BooleanUnsupported::TouchingPieces {
        operand,
        faces,
        cause: Some(_),
    })) = got
    else {
        panic!("{got:?}");
    };
    assert_eq!(operand.raw(), 0);
    let solid = |f| {
        let f = body.face(f).unwrap();
        let sides = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region());
        sides.into_iter().find(|r| r.is_solid()).unwrap().id()
    };
    assert_ne!(solid(faces[0]), solid(faces[1]));
    // A union takes each piece by itself: 2 x 2 x 4 of the bar in the 10 mm hollow is in the cube, and
    // the cube's 4 x 4 of the floor goes from both.
    for (a, b) in [(&body, &tool), (&tool, &body)] {
        let done = run(a, b, BooleanOp::Union, &settings, &Stop::new()).unwrap();
        holds(&done.body, 1, [26064.0, 5400.0 + 600.0 + 64.0], "floor");
        clean(&done.body, false, "floor");
        named(a, b, &done, "floor");
    }
}

/// A 20 mm cube with a 15 x 10 x 10 pocket open at x = 20, a slab flush against its side, and a lid
/// over the pocket's mouth that reaches both: 6500 + 4000 + 1200. Loose 2 mm cubes stand in the pocket
/// and far away. The lid makes the pocket a hollow, and the cube in it stands in the hollow's space,
/// whatever else is loose.
#[test]
fn a_union_that_closes_a_hollow_puts_what_is_loose_in_it_there() {
    let pocket = run(
        &blk([0.0; 3], [20.0; 3]),
        &blk([5.0, 5.0, 5.0], [20.0, 10.0, 10.0]),
        BooleanOp::Subtract,
        &Settings::new(),
        &Stop::new(),
    )
    .unwrap()
    .body;
    let pair = both(&pocket, &blk([0.0, 20.0, 0.0], [20.0, 10.0, 20.0]));
    let lid = blk([20.0, 0.0, 0.0], [2.0, 30.0, 20.0]);
    let small = |o: [f64; 3]| blk(o, [2.0; 3]);
    let loose = [
        vec![],
        vec![[8.0; 3]],
        vec![[8.0; 3], [60.0; 3]],
        vec![[60.0; 3], [8.0; 3]],
        vec![[8.0; 3], [12.0, 8.0, 8.0], [-60.0; 3]],
        // on the pocket's floor, and near its mouth
        vec![[8.0, 8.0, 5.0], [60.0; 3]],
        vec![[17.0, 8.0, 8.0], [60.0; 3]],
    ];
    for places in loose {
        let body = places
            .iter()
            .fold(pair.clone(), |b, &o| both(&b, &small(o)));
        let n = places.len();
        let inside = places.iter().filter(|o| o[0] > 0.0 && o[0] < 20.0).count();
        let want = [11700.0 + 8.0 * n as f64, 4200.0 + 24.0 * n as f64];
        for (a, b) in [(&body, &lid), (&lid, &body)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{places:?} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let done = run(a, b, BooleanOp::Union, &settings, &Stop::new()).unwrap();
                holds(&done.body, n + 1, want, &what);
                clean(&done.body, places.contains(&[8.0, 8.0, 5.0]), &what);
                let hollow = (done.body.regions())
                    .find(|r| !r.is_solid() && !r.is_outside())
                    .unwrap()
                    .id();
                let there = done.body.shells().filter(|s| s.region().id() == hollow);
                assert_eq!(there.count(), 1 + inside, "{what}");
            }
        }
    }
}

/// Two separate 2 mm cubes, each on or in one of two flush 10 mm cubes, join nothing to each other: the
/// wall stays. So do two that touch each other over the wall.
#[test]
fn two_tools_do_not_join_two_solids() {
    let body = both(&blk([0.0; 3], [10.0; 3]), &blk([10.0, 0.0, 0.0], [10.0; 3]));
    let cube = |x: f64, z: f64| blk([x, 3.0, z], [2.0; 3]);
    let asked = [
        (both(&cube(2.0, 10.0), &cube(15.0, 10.0)), [2016.0, 1232.0]),
        (both(&cube(15.0, 10.0), &cube(2.0, 10.0)), [2016.0, 1232.0]),
        (both(&cube(8.0, 10.0), &cube(10.0, 10.0)), [2016.0, 1232.0]),
        (both(&cube(2.0, 3.0), &cube(15.0, 3.0)), [2000.0, 1200.0]),
    ];
    for (i, (tool, want)) in asked.iter().enumerate() {
        for (a, b) in [(&body, tool), (tool, &body)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{i} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let done = run(a, b, BooleanOp::Union, &settings, &Stop::new()).unwrap();
                holds(&done.body, 2, *want, &what);
                named(a, b, &done, &what);
            }
        }
    }
}

/// Nor do two tools that each reach one of the two cubes and one of two loose ones, 2 mm above: 10 mm
/// cubes on 2 x 2 x 2 posts. A loose piece is no bridge for the other tool.
#[test]
fn loose_pieces_are_no_bridge() {
    let doc = Document::default();
    let cubes = [
        blk([0.0; 3], [10.0; 3]),
        blk([10.0, 0.0, 0.0], [10.0; 3]),
        blk([-2.0, 0.0, 12.0], [10.0; 3]),
        blk([12.0, 0.0, 12.0], [10.0; 3]),
    ];
    let body = compound(&cubes.each_ref(), &doc).unwrap().0;
    let tool = both(
        &blk([3.0, 3.0, 10.0], [2.0; 3]),
        &blk([15.0, 3.0, 10.0], [2.0; 3]),
    );
    for (a, b) in [(&body, &tool), (&tool, &body)] {
        let done = run(a, b, BooleanOp::Union, &Settings::new(), &Stop::new()).unwrap();
        // 4 x 600 and the sides of two posts, 16 each, less 2 x 4 for each post's ends
        holds(&done.body, 2, [4016.0, 2416.0], "posts");
        clean_each_side(&done.body);
    }
}

/// No hollow was made.
fn clean_each_side(body: &Brep) {
    assert!(body.regions().all(|r| r.is_solid() || r.is_outside()));
}

/// Three 10 mm cubes in a row. A bar through all three lengthwise, one over the first wall, and a
/// bridge that stands on the first and the last alone: the middle one keeps both its walls.
#[test]
fn three_solids_in_a_row() {
    let doc = Document::default();
    let cubes = [0.0, 10.0, 20.0].map(|x| blk([x, 0.0, 0.0], [10.0; 3]));
    let body = compound(&cubes.each_ref(), &doc).unwrap().0;
    let through = blk([-5.0, 3.0, 3.0], [40.0, 4.0, 4.0]);
    let want = [
        // 4 x 4 out of each of six faces and 4 x 4 x 10 inside each
        Some((3, [3000.0 - 480.0, 1800.0 - 96.0 + 480.0])),
        Some((1, [3000.0 + 160.0, 1400.0 + 160.0])),
        Some((3, [480.0, 3.0 * 192.0])),
        Some((2, [160.0, 2.0 * 112.0])),
    ];
    all_ways(&body, &through, want, "row, through");
    let over = blk([8.0, 3.0, 10.0], [4.0, 2.0, 2.0]);
    let want = [
        Some((3, [3000.0, 1800.0])),
        Some((2, [3016.0, 1600.0 + 24.0])),
        None,
        Some((1, [16.0, 40.0])),
    ];
    all_ways(&body, &over, want, "row, over a wall");
    let feet = both(
        &blk([4.0, 3.0, 10.0], [2.0, 2.0, 2.0]),
        &blk([24.0, 3.0, 10.0], [2.0, 2.0, 2.0]),
    );
    let beam = blk([4.0, 3.0, 12.0], [22.0, 2.0, 2.0]);
    let bridge = run(
        &feet,
        &beam,
        BooleanOp::Union,
        &Settings::new(),
        &Stop::new(),
    );
    let bridge = bridge.unwrap().body;
    for (a, b) in [(&body, &bridge), (&bridge, &body)] {
        let done = run(a, b, BooleanOp::Union, &Settings::new(), &Stop::new()).unwrap();
        // the beam's 2 x 2 x 22 has 184 of area, each foot 16 of sides, its top off the beam and its
        // foot off the cube
        holds(
            &done.body,
            2,
            [3104.0, 1800.0 + 184.0 + 32.0 - 16.0],
            "bridge",
        );
    }
}

/// A 2 mm bar that meets both cubes along an edge of each alone is no reason to take their wall away,
/// and neither cube is preferred: the answer is the same for both orders of the cubes.
#[test]
fn a_bar_on_the_edges_of_both_takes_no_wall() {
    let (left, right) = (blk([0.0; 3], [10.0; 3]), blk([10.0, 0.0, 0.0], [10.0; 3]));
    let tool = blk([5.0, -2.0, 10.0], [10.0, 2.0, 2.0]);
    let mut made = Vec::new();
    for body in [both(&left, &right), both(&right, &left)] {
        for (a, b) in [(&body, &tool), (&tool, &body)] {
            let done = run(a, b, BooleanOp::Union, &Settings::new(), &Stop::new()).unwrap();
            holds(&done.body, 3, [2040.0, 1288.0], "edges");
            made.push([
                done.body.faces().len(),
                done.body.edges().len(),
                done.body.vertices().len(),
            ]);
        }
    }
    assert!(made.iter().all(|m| *m == made[0]), "{made:?}");
}

/// A split by a sheet across both, by a cylinder through both lengthwise, and by one that stands in the
/// second block alone.
#[test]
fn a_split_by_a_sheet_and_by_a_cylinder() {
    let (doc, body) = (Document::default(), pair());
    let volume = |b: &Brep, r: &[RegionId]| -> f64 {
        r.iter()
            .map(|&r| sizes(&b.part(&[r], &doc).unwrap().0)[0])
            .sum()
    };
    let mut d = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    for map in [
        Affine::uniform_scaling(Point3::ORIGIN, 100.0).unwrap(),
        Affine::translation(Vec3::new(-10.0, -10.0, 4.0)),
    ] {
        d.transform(&map, &doc).unwrap();
    }
    let sheet = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let facing = sheet.faces().next().unwrap().id();
    let tube = |o: [f64; 3], z: Vec3, x: Vec3| {
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(3.0), Sense::Forward).unwrap())
    };
    let along = tube([0.0, 6.0, 6.0], Vec3::X, Vec3::Y);
    let one = tube([60.0, 6.0, 0.0], Vec3::Z, Vec3::X);
    let sheet = Tool::Sheet {
        sheet: &sheet,
        facing,
    };
    let asked = [
        (&sheet, [2, 2], [6960.0, 13920.0]),
        (
            &Tool::Surface(&along),
            [2, 2],
            [630.0 * PI, 20880.0 - 630.0 * PI],
        ),
        (
            &Tool::Surface(&one),
            [1, 2],
            [108.0 * PI, 20880.0 - 108.0 * PI],
        ),
    ];
    for (i, (tool, counts, want)) in asked.into_iter().enumerate() {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let sides = split(&body, tool, &mut cx).unwrap();
        let made = &sides.done.body;
        assert!(sides.clear.is_empty(), "{i}");
        let mut got = [&sides.front, &sides.back].map(|r| (volume(made, r), r.len()));
        got.sort_by(|a, b| a.0.total_cmp(&b.0));
        for ((v, n), (count, want)) in got.into_iter().zip(counts.into_iter().zip(want)) {
            assert_eq!(n, count, "{i}: {got:?}");
            assert!((v - want).abs() < 1e-7 * want, "{i}: {got:?}");
        }
        let work = sides.done.report.work;
        for (limit, fits) in [(work, true), (work - 1, false)] {
            let settings = Settings::new().with_budget(limit);
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match split(&body, tool, &mut cx) {
                Ok(s) => assert!(fits && s.done.report.work == work, "{i}"),
                Err(BooleanError::Exhausted { limit: l }) => assert!(!fits && l == limit, "{i}"),
                Err(e) => panic!("{i}: {e:?}"),
            }
        }
    }
}

/// The work reported is the smallest grant that suffices, and no report has more than the grant: for
/// solids that touch, for two 0.5 mm apart whose faces' boxes meet when turned, and by the proved call.
#[test]
fn the_work_reported_is_the_grant_that_suffices() {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.7).unwrap();
    let apart = both(&blk([0.0; 3], [10.0; 3]), &blk([10.5, 0.0, 0.0], [10.0; 3]));
    let tool = blk([8.0, 3.0, -1.0], [5.0, 2.0, 12.0]);
    let bodies = [
        (pair(), blk([45.0, 4.0, -5.0], [10.0, 4.0, 30.0])),
        (moved(&apart, &turn), moved(&tool, &turn)),
    ];
    for (body, tool) in &bodies {
        for op in OPS {
            for proved in [false, true] {
                let asked = |limit: Option<u64>| {
                    let settings = Settings::new();
                    let settings = limit.map_or(settings, |l| settings.with_budget(l));
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    if proved {
                        boolean_proved(body, tool, op, &mut cx).map(|d| d.0.report.work)
                    } else {
                        boolean(body, tool, op, &mut cx).map(|d| d.report.work)
                    }
                };
                let work = asked(None).unwrap();
                assert_eq!(asked(Some(work)).unwrap(), work, "{op:?} {proved}");
                let limit = work - 1;
                let short = asked(Some(limit));
                assert!(
                    matches!(short, Err(BooleanError::Exhausted { limit: l }) if l == limit),
                    "{op:?} {proved}: {short:?}"
                );
            }
        }
    }
}

/// `n` rods of 1000 x 0.5 x 0.5, 0.5 apart and turned, so that the box of each meets the others'.
fn rods(n: usize) -> Brep {
    let rods: Vec<Brep> = (0..n)
        .map(|k| blk([0.0, k as f64, 0.0], [1000.0, 0.5, 0.5]))
        .collect();
    let body = compound(&rods.iter().collect::<Vec<_>>(), &Document::default());
    moved(
        &body.unwrap().0,
        &Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.7).unwrap(),
    )
}

/// The look for solids that touch stops where the grant ends, however many pairs of boxes meet, and
/// what it spent past the grant is no more than one step: the going over the faces.
#[test]
fn the_look_stays_within_the_grant() {
    let doc = Document::default();
    let cube = blk([-1000.0; 3], [2000.0; 3]);
    for n in [16, 64] {
        let body = rods(n);
        for limit in [0, 100, 2000] {
            for op in OPS {
                let settings = Settings::new().with_budget(limit);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = boolean(&body, &cube, op, &mut cx);
                assert!(
                    matches!(got, Err(BooleanError::Exhausted { limit: l }) if l == limit),
                    "{n} {limit} {op:?}"
                );
                let spent = scratch.unreported();
                let step = 6 * n as u64 * 10;
                assert!(
                    spent > limit && spent <= limit + step,
                    "{n} {limit}: {spent}"
                );
            }
        }
    }
}
