// Written for solidcorex. Apache-2.0.
//! A round between a wall and the top of a boss on it, the wall taken away by the move of its end
//! (row PF8955, Brett's D163): where nothing of the wall is left behind the round it goes, and the
//! report says so; what is still backed stays; a lip that is no such round is never touched.
//!
//! The block is 40 x 40 x 20, the boss 10 x 10 on its side x = 40, from 8 to 16 high, the edge over
//! it rounded by 2: the round reaches 18.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, Outcome, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(
        &doc,
        &settings,
        &mut scratch,
        &stop,
        &scx_brep::op::NoTrace,
    ))
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    under(Proofs::Prove, f)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::from_array(lo), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    run(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn joined(parts: &[Brep]) -> Brep {
    let (first, rest) = parts.split_first().unwrap();
    rest.iter()
        .fold(first.clone(), |b, p| op(&b, p, BooleanOp::Union))
}

/// `b` with its edges from end to end on the line `x`, `z` rounded by `r`.
fn rounded(b: &Brep, x: f64, z: f64, r: f64) -> Brep {
    let on = |p: Point3| (p.x - x).abs() < 1e-9 && (p.z - z).abs() < 1e-9;
    let edges: Vec<_> = b
        .edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let done = run(|cx| blend(b, &[ask], cx)).unwrap().done;
    done.body.compact().0
}

fn boss() -> Brep {
    block([40., 15., 8.], [50., 25., 16.])
}

fn stock() -> Brep {
    block([0.; 3], [40., 40., 20.])
}

/// The flat face with all its corners at `at` of the axis `along` that `on` takes.
fn flat(b: &Brep, along: usize, at: f64, on: impl Fn(Point3) -> bool) -> FaceId {
    let mut found = b.faces().filter(|f| {
        f.uses().all(|u| {
            let p = u.start().point();
            ([p.x, p.y, p.z][along] - at).abs() < 1e-9 && on(p)
        })
    });
    let f = found.next().unwrap().id();
    assert!(found.next().is_none());
    f
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, acc, &mut s, &mut n, &Stop::new())
        .unwrap()
        .value
}

/// What a move gave: volume, faces, the faces said to be used up, or the refusal.
type Told = Result<(f64, usize, Vec<FaceId>), String>;

fn told(made: Result<(Brep, Vec<scx_brep::op::Warning>), String>) -> Told {
    let (b, said) = made?;
    let c = run(|cx| scx_check::check(&b, cx, scx_check::Scope::Full)).unwrap();
    assert!(c.list.is_empty(), "{:?}", c.list);
    let gone = said.iter().filter_map(|w| match (w.kind, w.entity) {
        (WarningKind::FaceUsedUp { .. }, scx_brep::Entity::Face(f)) => Some(f),
        _ => None,
    });
    Ok((volume(&b), b.faces().len(), gone.collect()))
}

/// The asks in both orders, both modes and, for one distance, both operations.
fn moves(b: &Brep, asks: &[(FaceId, f64)]) -> Vec<(String, Told)> {
    let mut all = Vec::new();
    let mut turned = asks.to_vec();
    turned.reverse();
    for proofs in MODES {
        for asks in [asks, &turned] {
            let by: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(-d))).collect();
            let made = under(proofs, |cx| offset_faces(b, &by, Join::Extend, cx))
                .map(|d| (d.body.clone(), d.warnings().to_vec()))
                .map_err(|e| format!("{e:?}").chars().take(240).collect());
            all.push((format!("offset {proofs:?} {by:?}"), told(made)));
            if asks.iter().all(|a| a.1 == asks[0].1) {
                let picks: Vec<_> = asks.iter().map(|a| a.0).collect();
                let by = Motion::Offset(mm(-asks[0].1));
                let made = under(proofs, |cx| direct::move_faces(b, &picks, by, cx))
                    .map(|d| (d.body.clone(), d.warnings().to_vec()))
                    .map_err(|e| format!("{e:?}").chars().take(240).collect());
                all.push((format!("move {proofs:?} {picks:?}"), told(made)));
            }
        }
    }
    all
}

/// What a fillet of radius 2 over a length of `long` adds to its corner.
fn fill(long: f64) -> f64 {
    long * 4. * (1. - PI / 4.)
}

/// The one face of `b` that is no plane.
fn round(b: &Brep) -> FaceId {
    let mut found = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)));
    let f = found.next().unwrap().id();
    assert!(found.next().is_none());
    f
}

/// Every move of [`moves`] leaves `want` and says that just the faces of `gone` are used up.
fn right(what: &str, b: &Brep, asks: &[(FaceId, f64)], want: f64, gone: &[FaceId]) {
    for (how, t) in moves(b, asks) {
        let (v, _, said) = t.unwrap_or_else(|e| panic!("{what}, {how}: {e}"));
        assert!(
            (v - want).abs() < 1e-9 * want,
            "{what}, {how}: {v} for {want}"
        );
        assert_eq!(said, gone, "{what}, {how}");
    }
}

/// Every move of [`moves`] is refused, for the reason `why`.
fn refused(what: &str, b: &Brep, asks: &[(FaceId, f64)], why: &str) {
    for (how, t) in moves(b, asks) {
        let named = t.as_ref().is_err_and(|e| e.contains(why));
        assert!(named, "{what}, {how}: {t:?}");
    }
}

/// The top of `b` behind the round, at 20.
fn top(b: &Brep) -> FaceId {
    flat(b, 2, 20., |p| p.x < 40.5)
}

/// The block's top moved down past the round: the round goes, and is said to.
#[test]
fn a_round_whose_wall_is_gone_goes_with_it() {
    let plain = rounded(&joined(&[stock(), boss()]), 40., 16., 2.);
    let net = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
    let gone = [round(&plain)];
    for (name, b) in [("planes", &plain), ("nets", &net)] {
        for d in [4., 5., 7.] {
            let want = 32800. - 1600. * d;
            right(&format!("{name} by {d}"), b, &[(top(b), d)], want, &gone);
        }
        // the side x = 0 moved in as well
        let side = flat(b, 0, 0., |_| true);
        for d in [2., 7.] {
            let asks = [(top(b), 7.), (side, d)];
            let want = (40. - d) * 40. * 13. + 800.;
            right(&format!("{name}, side by {d}"), b, &asks, want, &gone);
        }
    }
    // short of its foot the round stays
    for d in [3., 3.999] {
        let want = 32800. - 1600. * d + fill(10.);
        right(&format!("by {d}"), &plain, &[(top(&plain), d)], want, &[]);
    }
}

/// The same with a blind hole in the top, whose floor the top takes along (row PF8500).
#[test]
fn a_round_goes_where_the_top_takes_a_hole_s_floor_along() {
    let axis = Frame::new(Point3::new(10., 10., 16.), Vec3::Z, Vec3::X).unwrap();
    let hole = run(|cx| scx_make::cylinder(&axis, mm(3.), mm(9.), cx)).unwrap();
    let part = joined(&[stock(), boss()]);
    let part = rounded(&op(&part, &hole.body, BooleanOp::Subtract), 40., 16., 2.);
    let over = part.faces().find(|f| match f.surface() {
        Surface::Cylinder(c) => (c.radius().mm() - 2.).abs() < 1e-9,
        _ => false,
    });
    let over = over.unwrap().id();
    for (how, t) in moves(&part, &[(top(&part), 7.)]) {
        let (v, _, said) = t.unwrap_or_else(|e| panic!("{how}: {e}"));
        assert!((v - 21600.).abs() < 1e-7, "{how}: {v}");
        assert!(said.contains(&over), "{how}: {said:?}");
    }
}

/// A taller part stands behind half of the round, or behind its middle: there the round stays.
#[test]
fn a_round_keeps_what_its_wall_still_backs() {
    let half = joined(&[stock(), boss(), block([0., 20., 20.], [40., 40., 24.])]);
    let half = rounded(&half, 40., 16., 2.);
    for (d, long) in [(3., 10.), (4., 5.), (7., 5.)] {
        let want = 36000. - 800. * d + fill(long);
        right(
            &format!("half by {d}"),
            &half,
            &[(top(&half), d)],
            want,
            &[],
        );
    }
    let pier = joined(&[stock(), boss(), block([0., 18., 20.], [40., 22., 24.])]);
    let pier = rounded(&pier, 40., 16., 2.);
    for d in [4., 7.] {
        let asks = [
            (flat(&pier, 2, 20., |p| p.y < 19.), d),
            (flat(&pier, 2, 20., |p| p.y > 21.), d),
        ];
        let want = 33440. - 1440. * d + fill(4.);
        right(&format!("pier by {d}"), &pier, &asks, want, &[]);
    }
}

/// The end of what backs the round moved in as well, along the round: it takes the round with the
/// wall, in whatever order the two are picked.
#[test]
fn a_round_goes_with_what_a_second_pick_takes_of_its_wall() {
    let half = joined(&[stock(), boss(), block([0., 20., 20.], [40., 40., 24.])]);
    let half = rounded(&half, 40., 16., 2.);
    let picks = |b: &Brep, d: f64| [(top(b), 7.), (flat(b, 1, 20., |p| p.z >= 19.9), d)];
    let gone = [round(&half)];
    let doc = Document::default();
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let mut turned = half.edit();
    turned.transform(&turn, &doc).unwrap();
    let turned = turned.finish(&doc).unwrap().0;
    let net = scx_bodyq::nurbs_twin(&half, &[]).unwrap().body;
    for d in [1., 2., 6., 7.] {
        let asks = picks(&half, d);
        let want = 30400. - 440. * d + fill(f64::max(5. - d, 0.));
        let said: &[FaceId] = if d < 5. { &[] } else { &gone };
        // Neither a turn nor a net changes a face's id.
        for (name, b) in [("planes", &half), ("turned", &turned), ("nets", &net)] {
            right(&format!("{name}, end by {d}"), b, &asks, want, said);
        }
    }
    // By 5 the boss and what is left behind it meet in one upright edge: no solid.
    refused("by 5", &half, &picks(&half, 5.), "NonManifold");
    // Both ends of a pier.
    let pier = joined(&[stock(), boss(), block([0., 18., 20.], [40., 22., 24.])]);
    let pier = rounded(&pier, 40., 16., 2.);
    let asks = [
        (flat(&pier, 1, 18., |p| p.z >= 19.9), 1.),
        (flat(&pier, 2, 20., |p| p.y < 19.), 7.),
        (flat(&pier, 1, 22., |p| p.z >= 19.9), 1.),
        (flat(&pier, 2, 20., |p| p.y > 21.), 7.),
    ];
    let want = 23360. - 880. + fill(2.);
    right("pier", &pier, &asks, want, &[]);
    // The top and the underside.
    let under = flat(&half, 2, 0., |_| true);
    let want = 30400. - 1600. + fill(5.);
    right(
        "underside",
        &half,
        &[(under, 1.), (top(&half), 7.)],
        want,
        &[],
    );
    // The pier's own top as well.
    let high = flat(&pier, 2, 24., |_| true);
    let tops = [asks[1], (high, 7.), asks[3]];
    refused("tops", &pier, &tops, "TopologyChanges");
    // The far side, moved in from past the round to where the wall still backs it.
    let side = flat(&half, 1, 40., |_| true);
    let asks = [(top(&half), 7.), (side, 17.)];
    refused("far side", &half, &asks, "TopologyChanges");
}

/// A lip modelled on its own, with the shape a round without its wall would have, and a round
/// that a slab of its own backs: neither is touched.
#[test]
fn a_lip_and_a_round_on_its_own_slab_stay() {
    let low = joined(&[block([0.; 3], [40., 40., 13.]), boss()]);
    let axis = Frame::new(Point3::new(42., 0., 18.), Vec3::Y, Vec3::X).unwrap();
    let bar = run(|cx| scx_make::cylinder(&axis, mm(2.), mm(40.), cx)).unwrap();
    let bit = block([40., 15., 16.], [42., 25., 18.]);
    let bit = op(&bit, &bar.body, BooleanOp::Subtract);
    let lip = joined(&[low, bit]);
    let floor = flat(&lip, 2, 13., |_| true);
    right("lip", &lip, &[(floor, 2.)], 18400. + fill(10.), &[]);

    let slab = joined(&[stock(), boss(), block([40., 15., 16.], [41., 25., 19.])]);
    let slab = rounded(&slab, 41., 16., 2.);
    for d in [3., 4., 7.] {
        let want = 32830. + fill(10.) - 1600. * d;
        right(
            &format!("slab by {d}"),
            &slab,
            &[(top(&slab), d)],
            want,
            &[],
        );
    }
}

/// A wall 9 high on a block, its foot rounded, taken down to the block's top and 1 past it: the
/// points of both notices lie on the finished body (row PF9309).
#[test]
fn the_notices_of_a_wall_and_its_round_point_at_the_finished_body() {
    let part = joined(&[
        block([0., -30., 0.], [20., 0., 12.]),
        block([0., -10., 12.], [20., 0., 21.]),
    ]);
    let foot = |p: Point3| (p.y + 10.).abs() < 1e-9 && (p.z - 12.).abs() < 1e-9;
    let edges = part
        .edges()
        .filter(|e| foot(e.start().point()) && foot(e.end().point()));
    let ask = BlendAsk {
        edges: edges.map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(2.)),
        section: Section::Circle,
    };
    let part = run(|cx| blend(&part, &[ask], cx)).unwrap().done.body;
    let part = part.compact().0;
    let end = flat(&part, 2, 21., |_| true);
    for (d, want) in [(9., 7200.), (10., 7000.)] {
        let made = run(|cx| offset_faces(&part, &[(end, mm(-d))], Join::Extend, cx)).unwrap();
        assert!((volume(&made.body) - want).abs() < 1e-8);
        let said = made.warnings();
        // by 10 the block's top is said to be left standing as well
        let at = said.iter().filter_map(|w| match w.kind {
            WarningKind::FaceUsedUp { at, .. } => Some(at),
            _ => None,
        });
        let at: Vec<_> = at.collect();
        assert_eq!(
            at,
            [[10., -10., 12.], [10., -12., 12.]].map(|p| p.map(Mm::new))
        );
    }
}
