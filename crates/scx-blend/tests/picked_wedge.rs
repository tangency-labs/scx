// Written for solidcorex. Apache-2.0.
//! A round or a chamfer of one wedge of an edge that more than two faces share (scx#3251), judged by
//! closed forms. A wedge of angle `w` loses or gains `r² (cot(w/2) - (π - w)/2)` a unit of its length by
//! a round of `r`, and `d² sin(w)/2` by an equal chamfer of `d`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use crate::sc::b5::{
    block, chamfer_ask, close, cut, cylinder, edge_at, extrude_on, face_at, frame, g2_ask, moved,
    p3, plane_xy, polygon, round_ask, shells, sides_ask, union, vol, with_settings,
};
use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeLaw, InsertError, MadeCorner, MadeFace, Size,
    Wedge, WedgePick, WedgeWhy, blend_ends, blend_with, edge_faces_along, wedge_faces_along,
};
use scx_brep::op::{PlainCx, Settings};
use scx_brep::{Across, Brep, Document, EdgeId, Fin, Origin};
use scx_check::{Class, Finding, Scope};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, LawRound, LeadIn, Measure, Section, SmoothOrder};

const REL: f64 = 1e-9;
const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const LINE: Point3 = Point3::new(10.0, 10.0, 5.0);

fn ask(e: EdgeId, size: f64, round: bool) -> BlendAsk {
    if round {
        round_ask(vec![e], size)
    } else {
        chamfer_ask(vec![e], size)
    }
}

/// What a blend of `size` takes off, or fills in, a wedge of angle `w`, a unit of its length.
fn area(w: f64, size: f64, round: bool) -> f64 {
    let (sin, cos) = (scx_num::fmath::sin(w), scx_num::fmath::cos(w));
    if round {
        size * size * ((1.0 + cos) / sin - 0.5 * (PI - w))
    } else {
        0.5 * size * size * sin
    }
}

fn go(
    b: &Brep,
    asks: &[BlendAsk],
    wedges: Vec<WedgePick>,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let opts = BlendOptions {
        wedges,
        ..BlendOptions::default()
    };
    with_settings(&Settings::new().with_proofs(proofs), |cx| {
        blend_with(b, asks, &opts, cx)
    })
}

/// The wedges a refusal offers for the edge `e` of more than two faces: those of `across`.
fn wedges(b: &Brep, e: EdgeId, across: Across) -> Vec<[Fin; 2]> {
    let got = go(b, &[ask(e, 1.0, true)], Vec::new(), Proofs::Prove);
    let Err(InsertError::Wedge {
        edge,
        why: WedgeWhy::Unnamed { wedges },
    }) = got
    else {
        panic!("{:?}", got.map(|_| ()));
    };
    assert_eq!(edge, e);
    let on = |w: &&Wedge| w.across == across;
    wedges.iter().filter(on).map(|w| w.uses).collect()
}

fn pick(ask: usize, edge: EdgeId, uses: [Fin; 2]) -> WedgePick {
    WedgePick { ask, edge, uses }
}

/// What the check says of `b`, a solid.
fn findings(b: &Brep, proofs: Proofs) -> Vec<Finding> {
    let settings = Settings::new().with_proofs(proofs);
    let found = with_settings(&settings, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.undecided.is_empty(), "{found:?}");
    found.list
}

/// Two blocks of 10 that share the line `x = y = 10`.
fn blocks() -> Brep {
    union(
        &block([0.0; 3], [10.0; 3]),
        &block([10.0, 10.0, 0.0], [20.0, 20.0, 10.0]),
    )
}

/// Each wedge of `across` of the edge `e` of `b`, and all of them, blended by `size`: the volume differs
/// by `sign` times that of the blends of an edge `long` with the wedge angle `w`. Clean in both modes.
fn each_and_all(
    b: &Brep,
    e: EdgeId,
    across: Across,
    (w, long, size): (f64, f64, f64),
    what: &str,
) -> Vec<Brep> {
    let was = vol(b);
    let sign = if across == Across::Material {
        -1.0
    } else {
        1.0
    };
    let all = wedges(b, e, across);
    let mut sets: Vec<Vec<[Fin; 2]>> = all.iter().map(|&u| vec![u]).collect();
    sets.push(all);
    let mut out = Vec::new();
    for round in [true, false] {
        for proofs in MODES {
            for set in &sets {
                let picks = set.iter().map(|&u| pick(0, e, u)).collect();
                let what = format!("{what}: {} of {size}, {proofs:?}", set.len());
                let got = go(b, &[ask(e, size, round)], picks, proofs)
                    .unwrap_or_else(|e| panic!("{what}, round {round}: {e}"));
                let body = got.done.body;
                assert_eq!(findings(&body, proofs), [], "{what}");
                let want = sign * set.len() as f64 * long * area(w, size, round);
                close(vol(&body), was + want, REL, &what);
                assert_eq!(got.made.len(), set.len(), "{what}");
                assert!(got.made.iter().all(|m| m.edge() == e), "{what}");
                let mut named: Vec<_> = got.made.iter().map(|m| m.wedge().unwrap()).collect();
                let mut of = set.clone();
                named.sort_by_key(|u| u.map(|f| f.face));
                of.sort_by_key(|u| u.map(|f| f.face));
                assert_eq!(named, of, "{what}");
                out.push(body);
            }
        }
    }
    out
}

#[test]
fn each_block_or_both_lose_the_edge_they_share() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    close(10.0 * area(FRAC_PI_2, 2.0, true), 8.584_073_464, 1e-9, "");
    close(10.0 * area(FRAC_PI_2, 2.0, false), 20.0, 1e-12, "");
    let on = (FRAC_PI_2, 10.0, 2.0);
    for got in each_and_all(&body, line, Across::Material, on, "blocks") {
        // no edge or corner left in common: two pieces, each with an outside and an inside
        assert_eq!([shells(&body), shells(&got)], [3, 4]);
        assert!(got.edges().all(|e| e.fins().len() == 2));
    }
}

/// The history says which face came of the wedge and which edge stays, for either wedge.
#[test]
fn the_history_names_the_round_and_the_edge_that_stays() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    let all = wedges(&body, line, Across::Material);
    for (i, &uses) in all.iter().enumerate() {
        let got = go(
            &body,
            &[ask(line, 2.0, true)],
            vec![pick(0, line, uses)],
            Proofs::Prove,
        )
        .unwrap();
        let changes = &got.done.changes;
        assert!(changes.edges.removed.contains(&line));
        let from_line = |e: &scx_brep::Edge<'_>| {
            let from = changes.edges.origins(e.id());
            from.is_some_and(|o| o.contains(Origin::Edge(line)))
        };
        let other = |e: &scx_brep::Edge<'_>| {
            e.fins().len() == 2 && all[1 - i].iter().all(|u| e.fins().any(|f| f == *u))
        };
        let stays: Vec<EdgeId> = (got.done.body.edges())
            .filter(|e| from_line(e) && other(e))
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(stays.len(), 1, "wedge {i}");
        assert_eq!(edge_at(&got.done.body, LINE), stays[0]);
        let [made] = got.made.as_slice() else {
            panic!("{:?}", got.made);
        };
        let from = changes.faces.origins(made.face()).unwrap();
        assert!(from.contains(Origin::Edge(line)), "{from:?}");
    }
}

#[test]
fn turned_and_moved_and_of_other_sizes() {
    for (at, axis, angle) in [
        (Point3::ORIGIN, Vec3::X, 0.645_771_8),
        (p3(500.0, -300.0, 210.0), Vec3::new(-0.7, 0.2, 0.4), 1.234),
    ] {
        let straight = blocks();
        let line = edge_at(&straight, LINE);
        let body = moved(&straight, &Affine::rotation(at, axis, angle).unwrap());
        let on = (FRAC_PI_2, 10.0, 2.0);
        each_and_all(&body, line, Across::Material, on, "turned");
    }
    for s in [0.1, 100.0] {
        let body = union(
            &block([0.0; 3], [s; 3]),
            &block([s, s, 0.0], [2.0 * s, 2.0 * s, s]),
        );
        let line = edge_at(&body, p3(s, s, 0.5 * s));
        let on = (FRAC_PI_2, s, 0.2 * s);
        each_and_all(&body, line, Across::Material, on, &format!("blocks of {s}"));
    }
}

#[test]
fn each_wedge_by_a_size_of_its_own() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    let all = wedges(&body, line, Across::Material);
    let asks = [ask(line, 2.0, true), ask(line, 3.0, false)];
    let took = 10.0 * (area(FRAC_PI_2, 2.0, true) + area(FRAC_PI_2, 3.0, false));
    for (first, second) in [(0, 1), (1, 0)] {
        for proofs in MODES {
            let mut picks = vec![pick(0, line, all[first]), pick(1, line, all[second])];
            for _ in 0..2 {
                let got = go(&body, &asks, picks.clone(), proofs).unwrap();
                close(vol(&got.done.body), 2000.0 - took, REL, "two sizes");
                assert_eq!(findings(&got.done.body, proofs), []);
                let mut of: Vec<usize> = got.made.iter().map(MadeFace::ask).collect();
                of.sort_unstable();
                assert_eq!(of, [0, 1]);
                for m in &got.made {
                    assert_eq!(
                        m.wedge(),
                        Some(if m.ask() == 0 {
                            all[first]
                        } else {
                            all[second]
                        })
                    );
                }
                picks.reverse();
            }
        }
    }
    // one wedge by two sizes is one edge asked twice
    let twice = vec![pick(0, line, all[0]), pick(1, line, all[0])];
    let e = go(&body, &asks, twice, Proofs::Prove).unwrap_err();
    assert!(
        matches!(e, InsertError::Plan(scx_blend::PlanError::Twice { edge }) if edge == line),
        "{e}"
    );
}

/// Two pockets that touch, and two posts on a plate: the material between is a wedge, and so is the
/// empty space. The face at the foot or the mouth holds both sides together there.
#[test]
fn pockets_and_posts_on_one_face() {
    let both = |h: f64| {
        union(
            &block([0.0; 3], [10.0, 10.0, h]),
            &block([10.0, 10.0, 0.0], [20.0, 20.0, h]),
        )
    };
    let pockets = cut(&block([-5.0, -5.0, -4.0], [25.0, 25.0, 10.0]), &both(12.0));
    let posts = union(&both(10.0), &block([-5.0, -5.0, -4.0], [25.0, 25.0, 0.0]));
    for (body, what) in [(pockets, "pockets"), (posts, "posts")] {
        let line = edge_at(&body, LINE);
        for across in [Across::Material, Across::Space] {
            let on = (FRAC_PI_2, 10.0, 2.0);
            each_and_all(&body, line, across, on, &format!("{what}, {across:?}"));
        }
    }
}

/// The second block is lower than the first, and in the second case starts higher too: the first one's
/// edge goes on past the touch as an ordinary edge. Blended over the touch alone, its corner would touch
/// the second block in a point: refused, and the pieces to add are named. With them it is one blend. The
/// second block's wedge ends at its own corners.
#[test]
fn an_edge_that_goes_on_past_the_touch() {
    for (low, ends) in [(0.0, vec![8.0]), (3.0, vec![1.5, 8.0])] {
        let body = union(
            &block([0.0; 3], [10.0; 3]),
            &block([10.0, 10.0, low], [20.0, 20.0, 6.0]),
        );
        let (was, touch) = (vol(&body), 6.0 - low);
        let line = edge_at(&body, p3(10.0, 10.0, 5.0));
        let mut rest: Vec<EdgeId> = (ends.iter())
            .map(|&z| edge_at(&body, p3(10.0, 10.0, z)))
            .collect();
        rest.sort_unstable();
        let all = wedges(&body, line, Across::Material);
        let of_first = |u: &[Fin; 2]| {
            let of: Vec<Fin> = body.edge(rest[0]).unwrap().fins().collect();
            u.iter().all(|f| of.iter().any(|g| g.face == f.face))
        };
        assert_eq!(all.iter().filter(|u| of_first(u)).count(), 1);
        for (round, proofs) in [true, false]
            .into_iter()
            .flat_map(|r| MODES.map(|m| (r, m)))
        {
            let one = area(FRAC_PI_2, 2.0, round);
            let whole = [BlendAsk {
                edges: core::iter::once(line).chain(rest.iter().copied()).collect(),
                ..ask(line, 2.0, round)
            }];
            let built = |asks: &[BlendAsk], picks: Vec<WedgePick>, took: f64| {
                let got = go(&body, asks, picks, proofs).unwrap().done.body;
                close(vol(&got), was - took * one, REL, "past the touch");
                assert_eq!(findings(&got, proofs), []);
            };
            let touching = [ask(line, 2.0, round)];
            for &uses in &all {
                let picks = vec![pick(0, line, uses)];
                if of_first(&uses) {
                    let add = rest.clone();
                    let refused = why(go(&body, &touching, picks.clone(), proofs));
                    assert_eq!(refused, WedgeWhy::EndsAtAPoint { uses, add });
                    built(&whole, picks, 10.0);
                } else {
                    built(&touching, picks, touch);
                }
            }
            // both wedges leave the line: no point is left to touch in
            let both: Vec<_> = all.iter().map(|&u| pick(0, line, u)).collect();
            built(&touching, both.clone(), 2.0 * touch);
            built(&whole, both, 10.0 + touch);
        }
    }
}

/// A cube that stands on the end of the line on its corner touched it in a point before: the blend of a
/// wedge leaves no more points than there were.
#[test]
fn a_point_touched_before_is_no_refusal() {
    let at = p3(10.0, 10.0, 10.0);
    // its diagonal upright
    let up = scx_num::fmath::acos(1.0 / 3.0_f64.sqrt());
    let turn = Affine::rotation(at, Vec3::new(1.0, -1.0, 0.0), up).unwrap();
    let cube = moved(&block([10.0; 3], [15.0; 3]), &turn);
    let body = union(&blocks(), &cube);
    close(vol(&body), 2125.0, REL, "touching in a point");
    let line = edge_at(&body, LINE);
    let point = |b: &Brep| {
        let found = findings(b, MODES[0]);
        assert!(
            matches!(found[..], [Finding::VertexNotManifold { pieces: 2, .. }]),
            "{found:?}"
        );
    };
    point(&body);
    let one = 10.0 * area(FRAC_PI_2, 2.0, true);
    for u in wedges(&body, line, Across::Material) {
        let picks = vec![pick(0, line, u)];
        let got = go(&body, &[ask(line, 2.0, true)], picks, MODES[0]).unwrap();
        close(vol(&got.done.body), 2125.0 - one, REL, "under the cube");
        point(&got.done.body);
    }
}

/// Both wedges too large, by one ask or by two: the size named builds with the other brought down too.
#[test]
fn a_size_named_for_two_wedges_builds() {
    let body = union(
        &block([0.0; 3], [10.0; 3]),
        &block([10.0, 10.0, 0.0], [17.0, 17.0, 10.0]),
    );
    let line = edge_at(&body, LINE);
    let all = wedges(&body, line, Across::Material);
    let small = |u: &[Fin; 2]| {
        let top = body.edge(edge_at(&body, p3(17.0, 12.0, 10.0))).unwrap();
        let on: Vec<_> = body.face(u[0].face).unwrap().uses().collect();
        let far = on.iter().map(|u| u.start().point().x).fold(0.0, f64::max);
        far > 10.5 && top.fins().len() == 2
    };
    let small = *all.iter().find(|u| small(u)).unwrap();
    let one = [ask(line, 11.0, true)];
    let two = [ask(line, 11.0, true), ask(line, 12.0, false)];
    for (asks, places) in [(&one[..], [0, 0]), (&two[..], [0, 1])] {
        let picks = vec![pick(places[0], line, all[0]), pick(places[1], line, all[1])];
        let WedgeWhy::PastItsFaces { uses, fits } = why(go(&body, asks, picks.clone(), MODES[0]))
        else {
            panic!("two wedges");
        };
        assert_eq!(uses, small);
        close(fits.unwrap().mm(), 7.0, 1e-12, "the smaller block");
        // as it was tried: the other ask by its own faces
        let sized = |i: usize, round| {
            let own = (0..2).filter(|&k| places[k] == i).map(|k| all[k]);
            let size = if own.clone().any(|u| u == small) {
                7.0
            } else {
                10.0
            };
            ask(line, size, round)
        };
        let less: Vec<BlendAsk> = [true, false][..asks.len()]
            .iter()
            .enumerate()
            .map(|(i, &round)| sized(i, round))
            .collect();
        let got = go(&body, &less, picks, MODES[0]).unwrap().done.body;
        assert_eq!(findings(&got, MODES[0]), []);
    }
}

/// Three prisms of 60 degrees about one line, a sixth of a turn between them: six uses.
#[test]
fn an_edge_of_six_uses() {
    let prism = |turn: f64| {
        let x = Vec3::new(scx_num::fmath::cos(turn), scx_num::fmath::sin(turn), 0.0);
        let at = frame(Point3::ORIGIN, Vec3::Z, x);
        let far = 10.0 * scx_num::fmath::sin(PI / 3.0);
        let outline = polygon(&[[0.0, 0.0], [10.0, 0.0], [5.0, far]]);
        extrude_on(&at, outline, vec![], 0.0, 10.0)
    };
    let turned = |k: f64| prism(0.3 + k * 2.0 * PI / 3.0);
    let body = union(&union(&turned(0.0), &turned(1.0)), &turned(2.0));
    let line = edge_at(&body, p3(0.0, 0.0, 5.0));
    assert_eq!(body.edge(line).unwrap().fins().len(), 6);
    assert_eq!(wedges(&body, line, Across::Space).len(), 3);
    each_and_all(
        &body,
        line,
        Across::Material,
        (PI / 3.0, 10.0, 2.0),
        "six uses",
    );
    // two of the three: the third keeps its edge
    let all = wedges(&body, line, Across::Material);
    let picks = vec![pick(0, line, all[2]), pick(0, line, all[0])];
    let got = go(&body, &[ask(line, 2.0, true)], picks, Proofs::Prove).unwrap();
    let want = vol(&body) - 20.0 * area(PI / 3.0, 2.0, true);
    close(vol(&got.done.body), want, REL, "two of three");
    let left = got
        .done
        .body
        .edge(edge_at(&got.done.body, p3(0.0, 0.0, 5.0)));
    assert!(all[1].iter().all(|u| left.unwrap().fins().any(|f| f == *u)));
}

/// A square blind hole whose corner lies on the side: the side is on both sides of the line, so two uses
/// of the line are one face's, and only the uses tell its wedges apart. The hole's corner is filled. The
/// thin wedges beside it end where the side runs on below the hole's floor with no edge: refused there.
#[test]
fn a_blind_hole_whose_corner_lies_on_the_side() {
    let outline = polygon(&[[10.0, 0.0], [13.0, 3.0], [10.0, 6.0], [7.0, 3.0]]);
    let hole = extrude_on(&plane_xy(), outline, vec![], 4.0, 11.0);
    let body = cut(&block([0.0; 3], [20.0, 10.0, 10.0]), &hole);
    let line = edge_at(&body, p3(10.0, 0.0, 7.0));
    let thin = wedges(&body, line, Across::Material);
    assert_eq!(thin.len(), 2);
    let space = wedges(&body, line, Across::Space);
    let side = |u: &&[Fin; 2]| u[0].face == u[1].face;
    let [flat, corner] = [true, false].map(|x| *space.iter().find(|u| side(u) == x).unwrap());
    for round in [true, false] {
        for proofs in MODES {
            let blend = |uses| {
                go(
                    &body,
                    &[ask(line, 0.5, round)],
                    vec![pick(0, line, uses)],
                    proofs,
                )
            };
            let got = blend(corner).unwrap();
            let want = vol(&body) + 6.0 * area(FRAC_PI_2, 0.5, round);
            close(vol(&got.done.body), want, REL, "the hole's corner");
            assert_eq!(findings(&got.done.body, proofs), []);
            // the side runs on across the line, and its top edge is one again
            assert!(got.done.changes.edges.removed.contains(&line));
            assert!(got.done.body.vertices().all(|v| v.edges().count() > 2));
            for uses in thin.iter().chain([&flat]) {
                let e = blend(*uses).unwrap_err();
                assert!(
                    matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                    "{e}"
                );
            }
        }
    }
}

fn why(got: Result<Blended, InsertError>) -> WedgeWhy {
    match got {
        Err(e @ InsertError::Wedge { .. }) => {
            assert_eq!(e.kind(), ErrorKind::Refused);
            let InsertError::Wedge { why, .. } = e else {
                unreachable!()
            };
            why
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
}

#[test]
fn a_wedge_that_can_not_be_taken_is_refused_by_name() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    let [a, b] = <[[Fin; 2]; 2]>::try_from(wedges(&body, line, Across::Material)).unwrap();
    let space = wedges(&body, line, Across::Space);
    assert_eq!(space.len(), 2);
    let one = [ask(line, 2.0, true)];
    let with = |asks: &[BlendAsk], picks: Vec<WedgePick>| why(go(&body, asks, picks, MODES[0]));
    // two uses with a wedge between them on both sides
    let across = with(&one, vec![pick(0, line, [a[0], b[0]])]);
    assert!(matches!(&across, WedgeWhy::NotAWedge { wedges } if wedges.len() == 4));
    let other = edge_at(&body, p3(5.0, 0.0, 10.0));
    for wrong in [pick(1, line, a), pick(0, other, a)] {
        assert_eq!(with(&one, vec![wrong]), WedgeWhy::NotAsked);
    }
    let mixed = vec![pick(0, line, a), pick(0, line, space[0])];
    assert_eq!(with(&one, mixed), WedgeWhy::BothSides);
    // a round between two blocks would join what are two pieces
    assert_eq!(with(&one, vec![pick(0, line, space[0])]), WedgeWhy::Held);
    // named for one ask and not for the other
    let two = [ask(line, 2.0, true), ask(line, 1.0, true)];
    let got = with(&two, vec![pick(0, line, a)]);
    assert!(matches!(got, WedgeWhy::Unnamed { .. }));
}

/// 2 on one wedge and 3 on the other, and both alike: the body is the same bits whatever the order of the
/// asks and of the entries.
#[test]
fn the_order_of_the_asks_does_not_matter() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    let all = wedges(&body, line, Across::Material);
    let (two, three) = (ask(line, 2.0, true), ask(line, 3.0, true));
    let bits = |b: &Brep| scx_record::encode(b).unwrap();
    for proofs in MODES {
        let one = go(
            &body,
            &[two.clone(), three.clone()],
            vec![pick(0, line, all[0]), pick(1, line, all[1])],
            proofs,
        );
        let other = go(
            &body,
            &[three.clone(), two.clone()],
            vec![pick(0, line, all[1]), pick(1, line, all[0])],
            proofs,
        );
        let [one, other] = [one, other].map(|x| x.unwrap().done.body);
        close(
            vol(&one),
            2000.0 - 130.0 * (1.0 - 0.25 * PI),
            REL,
            "2 and 3",
        );
        close(vol(&other), vol(&one), REL, "either order");
        assert_eq!([&one, &other].map(|b| b.faces().count()), [14; 2]);
        let alike = [[0, 1], [1, 0]].map(|o| {
            let picks = o.map(|i| pick(0, line, all[i])).to_vec();
            bits(
                &go(&body, core::slice::from_ref(&two), picks, proofs)
                    .unwrap()
                    .done
                    .body,
            )
        });
        assert!(alike[0] == alike[1]);
    }
}

/// Both wedges blended: the edge is gone and nothing is made of it but the two faces. The faces beside
/// keep their ids.
#[test]
fn the_history_when_both_wedges_go() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    let picks = (wedges(&body, line, Across::Material).into_iter())
        .map(|u| pick(0, line, u))
        .collect();
    let got = go(&body, &[ask(line, 2.0, true)], picks, MODES[0]).unwrap();
    let (out, changes) = (&got.done.body, &got.done.changes);
    assert!(changes.edges.removed.contains(&line) && out.edge(line).is_none());
    let of_line = |o: Option<&scx_brep::Origins>| o.is_some_and(|o| o.contains(Origin::Edge(line)));
    let kept = |e: &scx_brep::Edge<'_>| {
        of_line(changes.edges.origins(e.id())) && e.fins().all(|f| body.face(f.face).is_some())
    };
    assert_eq!(out.edges().filter(kept).count(), 0);
    let made = (out.faces()).filter(|f| of_line(changes.faces.origins(f.id())));
    assert_eq!(made.count(), 2);
    assert!(body.faces().all(|f| out.face(f.id()).is_some()));
}

/// An ask of an edge of a body.
type SizeOn<'a> = &'a dyn Fn(&Brep, EdgeId) -> BlendAsk;

/// Every kind of size on a wedge gives what it gives on the block alone.
#[test]
fn every_size_is_as_on_the_block_alone() {
    let alone = block([0.0; 3], [10.0; 3]);
    let body = blocks();
    let line = edge_at(&body, LINE);
    // the first block's wedge: its faces are x = 10 and y = 10 below 10
    let of_first = |u: &&[Fin; 2]| {
        let within = |f: Fin| {
            let mut at = body.face(f.face).unwrap().uses();
            at.all(|u| u.start().point().x < 10.5 && u.start().point().y < 10.5)
        };
        u.iter().all(|&f| within(f))
    };
    let uses = *wedges(&body, line, Across::Material)
        .iter()
        .find(of_first)
        .unwrap();
    let foot = |b: &Brep, e: EdgeId| {
        let e = b.edge(e).unwrap();
        let ends = [e.start(), e.end()];
        ends.iter().find(|v| v.point().z < 5.0).unwrap().id()
    };
    let law = |b: &Brep, e: EdgeId| {
        let radii = [1.0, 3.0].map(Length::from_mm);
        let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &radii, foot(b, e));
        BlendAsk {
            size: Size::law(law.unwrap()),
            ..ask(e, 1.0, true)
        }
    };
    // the face x = 10 of the first block
    let along = |b: &Brep| face_at(b, p3(10.0, 5.0, 5.0));
    let angle = |b: &Brep, e: EdgeId| BlendAsk {
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: Length::from_mm(2.0),
            angle: 0.5,
            along: along(b),
        }),
        ..ask(e, 1.0, false)
    };
    let circle = |_: &Brep, e: EdgeId| BlendAsk {
        size: Size::Touches(Length::from_mm(2.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::LeadIn(LeadIn::USUAL),
        },
        ..ask(e, 1.0, true)
    };
    let kinds: [(&str, SizeOn<'_>); 5] = [
        ("two distances", &|b, e| {
            sides_ask(vec![e], 3.0, 1.0, along(b))
        }),
        ("distance and angle", &angle),
        ("curvature", &|_, e| g2_ask(vec![e], 2.0)),
        ("varying", &law),
        ("a lead-in by its circle", &circle),
    ];
    for (what, kind) in kinds {
        for proofs in MODES {
            let e = edge_at(&alone, LINE);
            let want = go(&alone, &[kind(&alone, e)], Vec::new(), proofs).unwrap();
            let picks = vec![pick(0, line, uses)];
            let got = go(&body, &[kind(&body, line)], picks, proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let want = vol(&want.done.body) + 1000.0;
            close(vol(&got.done.body), want, REL, what);
            assert!(want < 1999.0, "{what}");
            assert_eq!(findings(&got.done.body, proofs), [], "{what}");
        }
    }
    // a distance along a face of the first block says nothing of the second block's wedge
    let both = (wedges(&body, line, Across::Material).into_iter())
        .map(|u| pick(0, line, u))
        .collect();
    let sides = [sides_ask(vec![line], 3.0, 1.0, along(&body))];
    let e = go(&body, &sides, both, MODES[0]).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
}

/// Four sheets about one line, and three faces about the edge of a wall between two cells: the faces
/// bound no wedge of material or space in turn.
#[test]
fn sheets_and_walls_offer_no_wedge() {
    let walls = |lo: [f64; 3], hi: [f64; 3]| {
        let whole = block(lo, hi);
        let keep = [
            p3(10.0, 0.5 * (lo[1] + hi[1]), 5.0),
            p3(0.5 * (lo[0] + hi[0]), 10.0, 5.0),
        ]
        .map(|q| face_at(&whole, q));
        let off: Vec<_> = (whole.faces())
            .map(scx_brep::Face::id)
            .filter(|f| !keep.contains(f))
            .collect();
        let cut = with_settings(&Settings::new(), |cx| {
            scx_local::remove_faces(&whole, &off, cx)
        });
        cut.unwrap().done.body
    };
    let [a, b] = [
        walls([0.0; 3], [10.0; 3]),
        walls([10.0, 10.0, 0.0], [20.0, 20.0, 10.0]),
    ];
    let sheets = with_settings(&Settings::new(), |cx| {
        scx_stitch::stitch(&[&a, &b], scx_stitch::Want::Sheets, cx)
    });
    let sheets = sheets.unwrap().done.body;
    let stack = scx_testkit::bodies::generate(scx_testkit::bodies::Kind::Stack, 1, 1).unwrap();
    let stack = (stack.draft.finish(&Document::default())).map_err(|u| u.cause);
    for (body, uses) in [(sheets, 4), (stack.unwrap().0, 3)] {
        let shared: Vec<_> = body.edges().filter(|e| e.fins().len() > 2).collect();
        assert!(!shared.is_empty());
        for e in shared {
            let fins: Vec<Fin> = e.fins().collect();
            assert_eq!(fins.len(), uses);
            let asks = [ask(e.id(), 0.1, true)];
            assert_eq!(
                why(go(&body, &asks, Vec::new(), MODES[0])),
                WedgeWhy::NoOrder
            );
            let picks = vec![pick(0, e.id(), [fins[0], fins[1]])];
            assert_eq!(why(go(&body, &asks, picks, MODES[0])), WedgeWhy::NoOrder);
        }
    }
}

/// Which face of a wedge a direction points out of, for a chamfer's first distance: on the shared line of
/// two blocks each block's own faces, and on an edge of two faces what `edge_faces_along` says, cylinders
/// and their seams at 0.613 and a quarter turn among them.
#[test]
fn the_face_a_direction_points_out_of() {
    let paid = || {
        (
            scx_num::budget::Budget::unlimited(),
            scx_num::budget::Stop::new(),
        )
    };
    let along = |b: &Brep, e, uses, dir| {
        let (mut budget, stop) = paid();
        wedge_faces_along(b, e, uses, dir, &mut budget, &stop)
    };
    let body = blocks();
    let line = edge_at(&body, LINE);
    let all = wedges(&body, line, Across::Material);
    for uses in &all {
        let mut told = Vec::new();
        for (dir, k) in [(Vec3::X, 0), (Vec3::Y, 1)] {
            let got = along(&body, line, *uses, dir).unwrap();
            assert_eq!(got, along(&body, line, [uses[1], uses[0]], dir).unwrap());
            // one face squarely along the direction, out of the first block and into the second
            let on = got.iter().filter(|x| x.1.abs() > 0.5).collect::<Vec<_>>();
            assert_eq!(on.len(), 1);
            assert!((on[0].1.abs() - 1.0).abs() < 1e-12);
            let at = body.face(on[0].0).unwrap().uses().next().unwrap().start();
            assert!(([at.point().x, at.point().y][k] - 10.0).abs() < 1e-9);
            told.push(on[0].1 > 0.0);
        }
        assert_eq!(told[0], told[1]);
    }
    let mixed = [all[0][0], all[0][0]];
    assert!(along(&body, line, mixed, Vec3::X).is_err());
    let turn = |a: f64| Affine::rotation(Point3::ORIGIN, Vec3::Z, a).unwrap();
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 3.0, 8.0);
    let turned = [0.0, 0.6131, FRAC_PI_2].map(|a| moved(&rod, &turn(a)));
    let dir = Vec3::new(0.3, -0.5, 0.7);
    for b in turned.iter().chain([&body]) {
        for e in b.edges().filter(|e| e.fins().len() == 2) {
            let uses: Vec<Fin> = e.fins().collect();
            if uses[0].face == uses[1].face {
                continue;
            }
            let (mut budget, stop) = paid();
            let want = edge_faces_along(b, e.id(), dir, &mut budget, &stop).unwrap();
            let got = along(b, e.id(), [uses[0], uses[1]], dir).unwrap();
            for (w, g) in want.iter().zip(&got) {
                assert_eq!(w.0, g.0);
                assert!((w.1 - g.1).abs() < 1e-9, "{want:?} {got:?}");
            }
        }
    }
}

/// An edge of two faces is one wedge: to name it is to ask the edge.
#[test]
fn an_edge_of_two_uses_named_as_a_wedge() {
    let body = blocks();
    let e = edge_at(&body, p3(5.0, 0.0, 10.0));
    let asks = [ask(e, 2.0, true)];
    let [a, b] = <[Fin; 2]>::try_from(body.edge(e).unwrap().fins().collect::<Vec<_>>()).unwrap();
    let plain = go(&body, &asks, Vec::new(), MODES[0]).unwrap();
    for uses in [[a, b], [b, a]] {
        let got = go(&body, &asks, vec![pick(0, e, uses)], MODES[0]).unwrap();
        assert_eq!(got.made, plain.made);
        assert_eq!(got.done.changes, plain.done.changes);
        close(vol(&got.done.body), vol(&plain.done.body), 0.0, "named");
    }
    let turned = |f: Fin| Fin {
        sense: match f.sense {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        },
        ..f
    };
    let wrong = go(&body, &asks, vec![pick(0, e, [a, turned(b)])], MODES[0]);
    assert!(matches!(why(wrong), WedgeWhy::NotAWedge { .. }));
}

/// The wedge with the edges round the top of its block, as if the block stood alone.
#[test]
fn a_wedge_and_the_edges_that_meet_it() {
    let alone = block([0.0; 3], [10.0; 3]);
    let body = blocks();
    let top = [p3(5.0, 10.0, 10.0), p3(10.0, 5.0, 10.0)];
    let line = edge_at(&body, LINE);
    let of_first = |u: &&[Fin; 2]| {
        let of: Vec<_> = top.map(|q| edge_at(&body, q)).to_vec();
        let on = |f: Fin| {
            of.iter()
                .any(|&e| body.edge(e).unwrap().fins().any(|g| g.face == f.face))
        };
        u.iter().all(|&f| on(f))
    };
    let uses = wedges(&body, line, Across::Material);
    let uses = *uses.iter().find(of_first).unwrap();
    for round in [true, false] {
        for proofs in MODES {
            let ask_on = |b: &Brep| {
                let mut edges = vec![edge_at(b, LINE)];
                edges.extend(top.map(|q| edge_at(b, q)));
                [BlendAsk {
                    edges,
                    ..ask(line, 1.0, round)
                }]
            };
            let want = go(&alone, &ask_on(&alone), Vec::new(), proofs).unwrap();
            let got = go(&body, &ask_on(&body), vec![pick(0, line, uses)], proofs).unwrap();
            close(
                vol(&got.done.body),
                vol(&want.done.body) + 1000.0,
                REL,
                "a corner of three",
            );
            assert_eq!(findings(&got.done.body, proofs), []);
            assert_eq!(got.made.len(), want.made.len());
            // corners are told at the vertices given
            let at = |m: &Blended| m.corners.iter().map(MadeCorner::vertex).collect::<Vec<_>>();
            assert!(at(&got).iter().all(|&v| body.vertex(v).is_some()));
            assert_eq!(at(&got).len(), at(&want).len());
        }
    }
}

#[test]
fn the_ends_of_a_wedge_are_told_on_the_body_given() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    let ends: Vec<_> = body.edge(line).unwrap().ends().to_vec();
    for uses in wedges(&body, line, Across::Material) {
        let opts = BlendOptions {
            wedges: vec![pick(0, line, uses)],
            ends: scx_blend::EndStyle::Square,
            ..BlendOptions::default()
        };
        let asks = [ask(line, 2.0, true)];
        let told = with_settings(&Settings::new(), |cx| blend_ends(&body, &asks, &opts, cx));
        let mut at: Vec<_> = told.unwrap().iter().map(|x| (x.edge, x.vertex)).collect();
        at.sort_unstable();
        let mut want: Vec<_> = ends.iter().map(|&v| (line, v)).collect();
        want.sort_unstable();
        assert_eq!(at, want);
        // the style at one end, asked at the vertex given
        let opts = BlendOptions {
            end_at: vec![scx_blend::EndAt {
                edge: line,
                vertex: ends[0],
                style: scx_blend::EndStyle::Square,
            }],
            ends: scx_blend::EndStyle::AsBefore,
            ..opts
        };
        let made = with_settings(&Settings::new(), |cx| blend_with(&body, &asks, &opts, cx));
        let mut at: Vec<_> = (made.unwrap().ends.iter())
            .map(|x| (x.edge, x.vertex))
            .collect();
        at.sort_unstable();
        assert_eq!(at, want);
    }
}

#[test]
fn blocks_on_nets() {
    let nets = scx_bodyq::nurbs_twin(&blocks(), &[]).unwrap().body;
    let line = edge_at(&nets, LINE);
    let uses = wedges(&nets, line, Across::Material)[0];
    let got = go(
        &nets,
        &[ask(line, 2.0, true)],
        vec![pick(0, line, uses)],
        Proofs::Prove,
    )
    .unwrap();
    let want = 2000.0 - 10.0 * area(FRAC_PI_2, 2.0, true);
    close(vol(&got.done.body), want, REL, "on nets");
}

/// A wedge picked before the body is saved is the same one after it is loaded, as is an ordinary edge
/// of one of the two blocks.
#[test]
fn a_pick_holds_when_the_body_is_saved_and_loaded() {
    let body = blocks();
    let limits = scx_record::Limits::default();
    let bytes = scx_record::encode(&body).unwrap();
    let back = scx_record::decode(&bytes, &Document::default(), limits).unwrap();
    let line = edge_at(&body, LINE);
    let mut picks: Vec<(EdgeId, [Fin; 2])> = (wedges(&body, line, Across::Material).iter())
        .map(|&uses| (line, uses))
        .collect();
    for at in [p3(5.0, 0.0, 10.0), p3(15.0, 20.0, 10.0)] {
        let e = edge_at(&body, at);
        let uses: Vec<Fin> = body.edge(e).unwrap().fins().collect();
        picks.push((e, [uses[0], uses[1]]));
    }
    for (e, uses) in picks {
        let [a, b] = [&body, &back].map(|b| {
            let got = go(b, &[ask(e, 2.0, true)], vec![pick(0, e, uses)], MODES[0]).unwrap();
            scx_record::encode(&got.done.body).unwrap()
        });
        assert!(a == b, "{e:?}");
    }
}

/// The wedge's split, its blend and the join share one grant.
#[test]
fn a_wedge_is_paid_for_as_one_blend() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    let uses = wedges(&body, line, Across::Material)[0];
    let asks = [ask(line, 2.0, true)];
    let opts = BlendOptions {
        wedges: vec![pick(0, line, uses)],
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let on = |grant: u64| {
        let mut plain = PlainCx::with_budget(grant);
        let got = blend_with(&body, &asks, &opts, &mut plain.cx(&doc));
        (got, plain.charged())
    };
    let (got, charged) = on(u64::MAX);
    let work = got.unwrap().done.report.work;
    assert_eq!(charged, work);
    for grant in (0..work).step_by(7) {
        let e = on(grant).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {work}: {e}");
    }
}

/// Names given over and over are names given once: one body, and work that grows with the names alone. Both
/// wedges of the line are named by two asks.
#[test]
fn names_given_again_say_nothing_new() {
    let body = blocks();
    let line = edge_at(&body, LINE);
    let all = wedges(&body, line, Across::Material);
    let doc = Document::default();
    let bottom = body.edge(line).unwrap().start().id();
    let go = |n: usize| {
        let asks = [2.0, 3.0].map(|size| round_ask(vec![line; n], size));
        let picks = (0..n).flat_map(|_| all.iter().enumerate().map(|(i, &u)| pick(i, line, u)));
        let end = scx_blend::EndAt {
            edge: line,
            vertex: bottom,
            style: scx_blend::EndStyle::AsBefore,
        };
        let opts = BlendOptions {
            wedges: picks.collect(),
            end_at: vec![end],
            ..BlendOptions::default()
        };
        let mut plain = PlainCx::new();
        let got = blend_with(&body, &asks, &opts, &mut plain.cx(&doc));
        let done = got.unwrap_or_else(|e| panic!("{n}: {e}")).done;
        close(
            vol(&done.body),
            2000.0 - 10.0 * (area(FRAC_PI_2, 2.0, true) + area(FRAC_PI_2, 3.0, true)),
            REL,
            "named again",
        );
        assert_eq!(plain.charged(), done.report.work);
        done.report.work
    };
    let (once, more, most) = (go(1), go(1024), go(4096));
    // names: two asks of the edge and two wedges
    let named = 4 * 4095;
    assert!((named..4 * named).contains(&(most - once)));
    assert_eq!((most - once) * 1023, (more - once) * 4095);
}

/// Chamfers that no pair of wedges asks to be cut one by one pay for being asked about, and count it.
#[test]
fn chamfers_of_ordinary_edges_pay_for_the_question() {
    let body = block([0.0; 3], [10.0; 3]);
    let edges = [p3(0.0, 0.0, 5.0), LINE].map(|p| edge_at(&body, p));
    let doc = Document::default();
    let on = |grant| {
        let mut plain = PlainCx::with_budget(grant);
        let asks = [chamfer_ask(edges.to_vec(), 2.0)];
        let got = blend_with(&body, &asks, &BlendOptions::default(), &mut plain.cx(&doc));
        (got, plain.charged())
    };
    let (got, charged) = on(u64::MAX);
    let done = got.unwrap().done;
    close(vol(&done.body), 960.0, REL, "two chamfers");
    let work = done.report.work;
    assert_eq!(charged, work);
    for grant in 0..work {
        let e = on(grant).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {work}: {e}");
    }
}

/// A use is found among its face's loops, and they are paid for: a wedge whose face has 40 holes.
#[test]
fn a_large_face_beside_a_wedge_is_paid_for() {
    let mut body = blocks();
    for i in 0..40 {
        let (x, z) = (f64::from(i % 8) + 1.0, f64::from(i / 8) * 1.5 + 1.5);
        body = cut(&body, &cylinder([x, 8.0, z], [0.0, 1.0, 0.0], 0.2, 3.0));
    }
    let line = edge_at(&body, LINE);
    let face = face_at(&body, p3(5.55, 10.0, 0.5));
    let held = body.face(face).unwrap();
    assert!(held.loops().len() >= 41);
    let all = wedges(&body, line, Across::Material);
    let uses = *all
        .iter()
        .find(|u| u.iter().any(|f| f.face == face))
        .unwrap();
    let on = |grant, stop: &scx_num::budget::Stop| {
        let mut budget = scx_num::budget::Budget::new(grant);
        let got = wedge_faces_along(&body, line, uses, Vec3::Y, &mut budget, stop);
        (got, budget.used())
    };
    let stop = scx_num::budget::Stop::new();
    let (got, cost) = on(u64::MAX, &stop);
    assert!(got.unwrap().contains(&(face, 1.0)));
    assert!(cost >= (held.loops().len() + held.uses().count()) as u64);
    assert!(on(cost, &stop).0.is_ok());
    for grant in 0..cost {
        assert!(on(grant, &stop).0.is_err(), "{grant} of {cost}");
    }
    stop.set();
    assert!(on(u64::MAX, &stop).0.is_err());
}

/// A rod that lies on a plate shares a line with it. The wedges of material beside the line are the thin
/// ones between the plate and the rod, whose faces leave the line the same way.
#[test]
fn a_rod_on_a_plate_has_no_wedge_to_blend() {
    let rod = cylinder([10.0, 0.0, 3.0], [0.0, 1.0, 0.0], 3.0, 10.0);
    let body = union(&block([0.0, 0.0, -4.0], [20.0, 10.0, 0.0]), &rod);
    let line = edge_at(&body, p3(10.0, 5.0, 0.0));
    assert_eq!(body.edge(line).unwrap().fins().len(), 4);
    for (round, proofs) in [true, false]
        .into_iter()
        .flat_map(|r| MODES.map(|m| (r, m)))
    {
        let blend = |uses| {
            go(
                &body,
                &[ask(line, 1.0, round)],
                vec![pick(0, line, uses)],
                proofs,
            )
        };
        for uses in wedges(&body, line, Across::Material) {
            let e = blend(uses).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
            assert!(matches!(e, InsertError::Plan(_)), "{e}");
        }
        for uses in wedges(&body, line, Across::Space) {
            assert_eq!(why(blend(uses)), WedgeWhy::Held);
        }
    }
}
