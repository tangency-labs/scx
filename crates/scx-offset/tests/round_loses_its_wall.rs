// Written for solidcorex. Apache-2.0.
//! A round between a wall and the top of a boss on it, the wall taken away by the move of its end
//! (row PF8955, Brett's D163): where nothing of the wall is left behind the round it goes, and the
//! report says so; what is still backed stays; a lip that is no such round is never touched.
//!
//! The block is 40 x 40 x 20, the boss 10 x 10 on its side x = 40, from 8 to 16 high, the edge over
//! it rounded by 2: the round reaches 18.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use crate::in_plane as direct;
use crate::in_plane::offset_faces;
use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Event, Mm, Outcome, Scratch, Settings, Trace, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetFacesError, OffsetUnsupported};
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
    moves_with(b, asks, scx_local::PastEnd::default())
}

/// The same with the choice `past` an end.
fn moves_with(b: &Brep, asks: &[(FaceId, f64)], past: scx_local::PastEnd) -> Vec<(String, Told)> {
    let mut all = Vec::new();
    let mut turned = asks.to_vec();
    turned.reverse();
    for proofs in MODES {
        for asks in [asks, &turned] {
            let by: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(-d))).collect();
            let made = under(proofs, |cx| {
                scx_offset::offset_faces_with(b, &by, Join::Extend, past, cx)
            })
            .map(|d| (d.body.clone(), d.warnings().to_vec()))
            .map_err(|e| format!("{e:?}").chars().take(240).collect());
            all.push((format!("offset {proofs:?} {by:?}"), told(made)));
            if asks.iter().all(|a| a.1 == asks[0].1) {
                let picks: Vec<_> = asks.iter().map(|a| a.0).collect();
                let by = Motion::Offset(mm(-asks[0].1));
                let made = under(proofs, |cx| {
                    direct::move_faces_with(b, &picks, by, past, cx)
                })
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

/// The same with a blind hole in the top, whose floor the top of a saved move takes along (row PF8500). By default the stock under it stays.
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
    for (how, t) in moves_with(&part, &[(top(&part), 7.)], scx_local::PastEnd::AsBefore) {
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

/// #1394: the riser meets the wall x = 40 halfway along the round, at y = 20.
fn step(k: f64, ledge: f64) -> Brep {
    let high = block([0.; 3], [40., 40., 24.]);
    let plane = Frame::new(
        Point3::new(-60., 20. - 100. * k, 20.),
        Vec3::Z,
        Vec3::new(1., k, 0.),
    )
    .unwrap();
    let cut = run(|cx| scx_make::block(&plane, [200., 100., 50.].map(mm), cx)).unwrap();
    let stepped = op(&high, &cut.body, BooleanOp::Subtract);
    let boss = block([40., 15., ledge - 10.], [48., 25., ledge]);
    rounded(&joined(&[stepped, boss]), 40., ledge, 2.)
}

/// Check both ends of the surviving round as well as its contribution to the volume.
fn backed(b: &Brep, asks: &[(FaceId, Length)], plain: f64, (lo, hi): (f64, f64)) {
    let want = plain + fill((hi - lo).max(0.));
    for proofs in MODES {
        let how = format!("{proofs:?} {asks:?}, want {want}");
        let made = under(proofs, |cx| offset_faces(b, asks, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{how}: {e:?}"));
        let out = &made.body;
        let full = under(proofs, |cx| {
            scx_check::check(out, cx, scx_check::Scope::Full)
        })
        .unwrap();
        assert!(
            full.is_clean() && full.class == scx_check::Class::Solid,
            "{how}: {full:?}"
        );
        let v = volume(out);
        assert!((v - want).abs() < 1e-6, "{how}: got {v}");
        if hi <= lo {
            assert!(
                out.faces()
                    .all(|f| matches!(f.surface(), Surface::Plane(_))),
                "{how}"
            );
            assert!(
                made.warnings().iter().any(|w| {
                    matches!(w.kind, WarningKind::FaceUsedUp { .. })
                        && w.entity == scx_brep::Entity::Face(round(b))
                }),
                "{how}"
            );
        } else {
            let face = out.face(round(out)).unwrap();
            let ys = face.uses().map(|u| u.start().point().y);
            let (a, z) = ys.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, z), y| {
                (a.min(y), z.max(y))
            });
            assert!(
                (a - lo).abs() < 1e-6 && (z - hi).abs() < 1e-6,
                "{how}: {a}..{z}"
            );
        }
    }
}

#[test]
fn a_slanted_riser_takes_the_round_up_to_its_new_edge() {
    for k in [-0.1, 0.1, 0.01, 0.] {
        for (ledge, down, retreats) in [(17.5, 3., &[3.][..]), (15., 7., &[1., 6.][..])] {
            let b = step(k, ledge);
            let low = (top(&b), mm(-down));
            let riser = b
                .faces()
                .find(|f| {
                    f.uses().all(|u| {
                        let p = u.start().point();
                        (p.y - 20. - k * (p.x - 40.)).abs() < 1e-9 && p.z >= 20. - 1e-9
                    })
                })
                .unwrap()
                .id();
            // A normal offset d moves the intersection along the wall by d sqrt(1 + k²).
            let plain = |shift| {
                let area = 800. * (1. - k) - 40. * shift;
                1600. * (20. - down) + (4. + down) * area + 800.
            };
            backed(&b, &[low], plain(0.), (15., 20.));
            for &d in retreats {
                let shift = d * (1. + k * k).sqrt();
                let side = (riser, mm(-d));
                for asks in [[low, side], [side, low]] {
                    backed(&b, &asks, plain(shift), (15., 20. - shift));
                }
            }
        }
    }
}

/// A third face that moves with the two, the block's front or its back, says nothing of the
/// round: it ends at the riser's new edge as without it, whichever is picked first.
#[test]
fn a_slanted_riser_takes_the_round_beside_a_third_pick_too() {
    for k in [-0.1, 0.1] {
        let b = step(k, 15.);
        let riser = b
            .faces()
            .find(|f| {
                f.uses().all(|u| {
                    let p = u.start().point();
                    (p.y - 20. - k * (p.x - 40.)).abs() < 1e-9 && p.z >= 20. - 1e-9
                })
            })
            .unwrap()
            .id();
        let (low, side) = ((top(&b), mm(-7.)), (riser, mm(-1.)));
        let shift = (1. + k * k).sqrt();
        for (y, front) in [(0., 5.), (40., 0.)] {
            let third = (flat(&b, 1, y, |_| true), mm(-5.));
            // the low top at 13, the high strip from the front to the riser
            let high = 800. * (1. - k) - 40. * (shift + front);
            let plain = 40. * 35. * 13. + 11. * high + 800.;
            for asks in [
                [low, side, third],
                [third, low, side],
                [side, third, low],
                [third, side, low],
            ] {
                backed(&b, &asks, plain, (15., 20. - shift));
            }
        }
    }
}

/// A block 40 x 60 under two slanted planes through y = 22 and y = 38 at the wall x = 40, what
/// is between them (`ridge`) or outside them 24 high and the rest 20, over a boss from y = 10 to
/// 50 whose round ends at 17.
fn two_risers([ka, kb]: [f64; 2], ridge: bool) -> Brep {
    let side = |y: f64, k: f64, up: f64| {
        let along = Vec3::new(1., k, 0.) * up;
        let x = if up > 0. { -60. } else { 140. };
        let at = Point3::new(x, y + k * (x - 40.), 20.);
        let f = Frame::new(at, Vec3::Z, along).unwrap();
        run(|cx| scx_make::block(&f, [200., 100., 50.].map(mm), cx))
            .unwrap()
            .body
    };
    let high = block([0.; 3], [40., 60., 24.]);
    let cut = |b: &Brep, t: &Brep| op(b, t, BooleanOp::Subtract);
    let stepped = if ridge {
        cut(&cut(&high, &side(22., ka, -1.)), &side(38., kb, 1.))
    } else {
        let between = op(
            &side(22., ka, 1.),
            &side(38., kb, -1.),
            BooleanOp::Intersect,
        );
        cut(&high, &between)
    };
    let boss = block([40., 10., 5.], [48., 50., 15.]);
    rounded(&joined(&[stepped, boss]), 40., 15., 2.)
}

/// Two slanted risers that move by different distances, with the low ends beside them: the round
/// keeps what the high part still backs, and the order of the picks changes neither the body nor
/// what is said of it.
#[test]
fn two_slanted_risers_have_no_order() {
    for ks in [[0.1, -0.1], [0.1, 0.1], [-0.05, 0.1]] {
        for ridge in [true, false] {
            let b = two_risers(ks, ridge);
            let riser = |y: f64, k: f64| {
                b.faces()
                    .find(|f| {
                        f.uses().all(|u| {
                            let p = u.start().point();
                            (p.y - y - k * (p.x - 40.)).abs() < 1e-9 && p.z >= 20. - 1e-9
                        })
                    })
                    .unwrap()
                    .id()
            };
            let mut asks = vec![(riser(22., ks[0]), mm(-1.)), (riser(38., ks[1]), mm(-3.))];
            let lows = b
                .faces()
                .filter(|f| f.uses().all(|u| (u.start().point().z - 20.).abs() < 1e-9));
            asks.extend(lows.map(|f| (f.id(), mm(-7.))));
            assert_eq!(asks.len(), if ridge { 4 } else { 3 });
            let way = if ridge { 1. } else { -1. };
            let [sa, sb] = [(ks[0], 1.), (ks[1], 3.)].map(|(k, d)| d * (1. + k * k).sqrt());
            let (lo, hi) = (22. + way * sa, 38. - way * sb);
            let between = 40. * (hi - lo) - 800. * (ks[1] - ks[0]);
            let (high, runs) = if ridge {
                (between, vec![(lo, hi)])
            } else {
                (2400. - between, vec![(10., lo), (hi, 50.)])
            };
            let left: f64 = runs.iter().map(|(a, z)| z - a).sum();
            let want = 2400. * 13. + 11. * high + 3200. + fill(left);
            let n = asks.len();
            for proofs in MODES {
                let mut first: Option<String> = None;
                for turn in 0..2 * n {
                    let mut picks = asks.clone();
                    picks.rotate_left(turn % n);
                    if turn >= n {
                        picks.reverse();
                    }
                    let how = format!("{ks:?}, ridge {ridge}, {proofs:?}, {picks:?}");
                    let made = under(proofs, |cx| offset_faces(&b, &picks, Join::Extend, cx))
                        .unwrap_or_else(|e| panic!("{how}: {e:?}"));
                    let full = under(proofs, |cx| {
                        scx_check::check(&made.body, cx, scx_check::Scope::Full)
                    })
                    .unwrap();
                    assert!(full.is_clean(), "{how}: {full:?}");
                    let v = volume(&made.body);
                    assert!((v - want).abs() < 1e-6, "{how}: {v} for {want}");
                    let mut found: Vec<(f64, f64)> = made
                        .body
                        .faces()
                        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
                        .map(|f| {
                            f.uses()
                                .map(|u| u.start().point().y)
                                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, z), y| {
                                    (a.min(y), z.max(y))
                                })
                        })
                        .collect();
                    found.sort_by(|a, b| a.0.total_cmp(&b.0));
                    assert_eq!(found.len(), runs.len(), "{how}: {found:?}");
                    for (f, r) in found.iter().zip(&runs) {
                        let off = (f.0 - r.0).abs().max((f.1 - r.1).abs());
                        assert!(off < 1e-6, "{how}: {found:?} for {runs:?}");
                    }
                    let faces: Vec<_> = made.body.faces().map(scx_brep::Face::id).collect();
                    let told = format!("{faces:?} {:?} {:?}", made.changes.faces, made.warnings());
                    assert_eq!(first.get_or_insert_with(|| told.clone()), &told, "{how}");
                }
            }
        }
    }
}

/// The riser of [`two_risers`] through `y` at the wall x = 40, slanted by `k`.
fn riser_at(b: &Brep, y: f64, k: f64) -> FaceId {
    b.faces()
        .find(|f| {
            f.uses().all(|u| {
                let p = u.start().point();
                (p.y - y - k * (p.x - 40.)).abs() < 1e-9 && p.z >= 20. - 1e-9
            })
        })
        .unwrap()
        .id()
}

/// The two low tops of [`two_risers`] with the ridge between them, the one at y = 0 first.
fn two_lows(b: &Brep) -> [FaceId; 2] {
    let low = |y: f64| flat(b, 2, 20., |p| (p.y - y).abs() < 39.);
    [low(0.), low(60.)]
}

/// The offset of `asks`, in both modes and listed both ways: the volume, or the error.
fn both_ways(b: &Brep, asks: &[(FaceId, f64)]) -> Vec<(String, Result<f64, OffsetError>)> {
    let mut out = Vec::new();
    for proofs in MODES {
        for back in [false, true] {
            let mut picks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(-d))).collect();
            if back {
                picks.reverse();
            }
            let how = format!("{proofs:?} {picks:?}");
            let made = under(proofs, |cx| {
                let made = offset_faces(b, &picks, Join::Extend, cx)?;
                let full = scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap();
                assert!(full.is_clean(), "{how}: {full:?}");
                Ok(volume(&made.body))
            });
            out.push((how, made));
        }
    }
    out
}

/// Two risers that meet use up the ridge between them, and the low tops beside it are one face
/// before they go down: it goes down once. So it does where the ridge is thinner than 1e-5. One of
/// exactly 1e-5 stays.
#[test]
fn two_tops_that_become_one_go_down_once() {
    let b = two_risers([0.1, 0.1], true);
    let lows = two_lows(&b);
    let (ra, rb) = (riser_at(&b, 22., 0.1), riser_at(&b, 38., 0.1));
    let q = 1.01_f64.sqrt();
    let to_leave = |thick: f64| (16. / q - thick) / 2.;
    let thin = to_leave(0.5e-5);
    for (da, db) in [
        (1., 3.),
        (7.9, 8.),
        (thin, thin),
        (8. / q, 8. / q),
        (8., 8.),
        (10., 15.),
    ] {
        // What is left of the ridge along the wall, which carries that much of the round.
        let w = (16. - q * (da + db)).max(0.);
        let w = if w < 1e-5 { 0. } else { w };
        let want = 2400. * 13. + 3200. + 440. * w + fill(w);
        for (how, made) in both_ways(&b, &[(ra, da), (rb, db), (lows[0], 7.), (lows[1], 7.)]) {
            let v = made.unwrap_or_else(|e| panic!("{how}: {e:?}"));
            assert!((v - want).abs() < 1e-6, "{how}: {v} for {want}");
        }
    }
    let least = to_leave(1e-5);
    let w = q * 1e-5;
    let want = 2400. * 13. + 3200. + 440. * w + fill(w);
    for (how, made) in both_ways(
        &b,
        &[(ra, least), (rb, least), (lows[0], 7.), (lows[1], 7.)],
    ) {
        let v = made.unwrap_or_else(|e| panic!("{how}: {e:?}"));
        assert!((v - want).abs() < 1e-7, "{how}: {v} for {want}");
    }
}

/// Where the two tops become one and are not both to go equally far, that face has no one
/// distance: refused, by the names of the two, one of them not picked among the cases.
#[test]
fn two_tops_that_become_one_do_not_go_two_ways() {
    let b = two_risers([0.1, 0.1], true);
    let lows = two_lows(&b);
    let (ra, rb) = (riser_at(&b, 22., 0.1), riser_at(&b, 38., 0.1));
    for (da, db) in [(8., 8.), (10., 15.)] {
        for downs in [
            &[(lows[0], 7.), (lows[1], 5.)][..],
            &[(lows[0], 5.), (lows[1], 7.)],
            &[(lows[0], 7.)],
            &[(lows[1], 7.)],
        ] {
            let asks = [&[(ra, da), (rb, db)], downs].concat();
            for (how, made) in both_ways(&b, &asks) {
                let Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                    faces, ..
                })) = made
                else {
                    panic!("{how}: {made:?}");
                };
                assert!(lows.iter().all(|l| faces.contains(l)), "{how}: {faces:?}");
            }
        }
    }
}

/// A face listed twice is refused as that, whichever distance comes first and whether they agree.
#[test]
fn a_face_asked_for_twice_is_refused_before_the_request_is_split() {
    // With risers square to the wall, or none picked, every pick is square to its walls, and each
    // went as often as it was listed.
    for (k, risers) in [(0.1, true), (0.1, false), (0., true), (0., false)] {
        let b = two_risers([k, k], true);
        let lows = two_lows(&b);
        let (ra, rb) = (riser_at(&b, 22., k), riser_at(&b, 38., k));
        let mut asks = vec![(lows[0], 7.), (lows[1], 7.)];
        let mut again = vec![(lows[1], 3.), (lows[1], 7.)];
        if risers {
            asks.extend([(ra, 1.), (rb, 3.)]);
            again.extend([(ra, 2.), (ra, 1.)]);
        }
        for (face, d) in again {
            let twice = [&asks[..], &[(face, d)]].concat();
            for (how, made) in both_ways(&b, &twice) {
                assert!(
                    matches!(made, Err(OffsetError::Faces(OffsetFacesError::Repeated { face: f })) if f == face),
                    "{how}: {made:?}"
                );
            }
        }
    }
}

/// A grant too small for the move ends it as spent, at whatever step it runs out.
#[test]
fn a_short_grant_ends_the_move_of_a_slanted_riser() {
    let b = two_risers([0.1, -0.1], false);
    let asks: Vec<_> = b
        .faces()
        .filter(|f| f.uses().all(|u| u.start().point().z >= 20. - 1e-9))
        .filter(|f| f.uses().any(|u| u.start().point().z < 20. + 1e-9))
        .map(|f| (f.id(), mm(-1.)))
        .collect();
    assert_eq!(asks.len(), 3);
    let within = |settings: Settings| {
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        offset_faces(&b, &asks, Join::Extend, &mut cx).map(|d| d.report.work)
    };
    let whole = within(Settings::new()).unwrap();
    let mut short = 0;
    for part in 0..16 {
        if let Err(e) = within(Settings::new().with_budget(whole * part / 16)) {
            let kind = e.kind();
            assert_eq!(kind, ErrorKind::Exhausted, "{part}: {e:?}");
            short += 1;
        }
    }
    assert!(short > 1, "{short}");
}

/// Two slanted risers in by 1 and the low top down by 7: the risers go first, the top after them. A
/// Boolean that runs out in either step has no report, and what it did is told beside what the move
/// had spent before it: past the grant by no more than the charge it ran out on, here one unit or
/// two. A stop as the second step begins ends the move, and what the first did is told.
#[test]
fn a_move_in_two_steps_that_fails_tells_all_it_did() {
    let b = two_risers([0.1, -0.1], false);
    let asks: Vec<_> = b
        .faces()
        .filter(|f| f.uses().all(|u| u.start().point().z >= 20. - 1e-9))
        .filter(|f| f.uses().any(|u| u.start().point().z < 20. + 1e-9))
        .map(|f| {
            let low = f.uses().all(|u| u.start().point().z < 20. + 1e-9);
            (f.id(), mm(if low { -7. } else { -1. }))
        })
        .collect();
    assert_eq!(asks.len(), 3);
    let run = |grant: u64, stop: &Stop, trace: &dyn Trace| {
        let (doc, mut scratch) = (Document::default(), Scratch::new());
        let settings = Settings::new().with_budget(grant);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, trace);
        let made = offset_faces(&b, &asks, Join::Extend, &mut cx).map(|d| d.report.work);
        (made, scratch.unreported(), scratch.charged())
    };
    let none = &scx_brep::op::NoTrace;
    let (whole, told, _) = run(u64::MAX, &Stop::new(), none);
    let whole = whole.unwrap();
    assert_eq!(told, 0);
    for grant in [6000, 7000, 8000] {
        assert!(grant < whole, "{whole}");
        let (made, told, charged) = run(grant, &Stop::new(), none);
        assert!(
            matches!(&made, Err(OffsetError::Boolean(e)) if e.kind() == ErrorKind::Exhausted),
            "{grant}: {made:?}"
        );
        assert_eq!(told, charged, "{grant}");
        assert!((grant + 1..=grant + 2).contains(&told), "{grant}: {told}");
    }
    // A grant that ends before the Boolean is not the Boolean's to refuse, and tells the same.
    for grant in [1000, 3000] {
        let (made, told, charged) = run(grant, &Stop::new(), none);
        assert!(
            matches!(&made, Err(e) if e.kind() == ErrorKind::Exhausted && !matches!(e, OffsetError::Boolean(_))),
            "{grant}: {made:?}"
        );
        assert_eq!(told, charged, "{grant}");
        assert!(told > grant, "{grant}: {told}");
    }
    let stop = Stop::new();
    let (made, told, charged) = run(u64::MAX, &stop, &StopAt(&stop, "pull: the rest"));
    assert!(matches!(made, Err(OffsetError::Stopped)), "{made:?}");
    assert!(told > 0 && told < whole, "{told}");
    assert_eq!(told, charged);
}

/// Sets the stop when a phase begins.
struct StopAt<'a>(&'a Stop, &'static str);

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase(self.1) {
            self.0.set();
        }
    }
}

#[test]
fn a_side_pulled_along_the_round_takes_only_what_loses_its_wall() {
    for k in [-0.1, 0.1, 0.01, 0.] {
        let b = step(k, if k == 0. { 15. } else { 17.5 });
        let front = flat(&b, 1, 0., |_| true);
        for d in [14., 17.] {
            // Integrate the remaining high strip. At k = 0.1 and d = 17 it is a triangle.
            let right = 20. - d;
            let left = right - 40. * k;
            let area = if left < 0. {
                right * right / (2. * k)
            } else {
                20. * (left + right)
            };
            let plain = 800. * (40. - d) + 4. * area + 800.;
            backed(&b, &[(front, mm(-d))], plain, (d.max(15.), 25.));
        }
    }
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
