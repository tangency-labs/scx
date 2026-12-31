// Written for solidcorex. Apache-2.0.
//! Which new edges each piece of an edge leads to, where openings part the edge and more than one
//! piece is picked (tangency-labs/scx#2998): those at the openings the piece ends at, no others. Where
//! the blend stops on both sides of an opening each piece has its own side, and where it runs across
//! both pieces lead to it.
//!
//! The block is 70 x 25 x 15 with upright bores through its upper front edge (`y = 0`, `z = 15`). A
//! chamfer of 8 takes `8 - y` off the height at `y`, up to the bore's wall at
//! `x = c - sqrt(r^2 - (y - a)^2)` or, past the bore, up to the plane `x = c`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Point3;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, cylinder, frame, mm, p3, sound, union, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// Where a bore's seam lies, from the edge's direction: beside the edge, at the top of the run
/// across, near it on either side, and outside the block.
const SEAMS: [f64; 5] = [0.0, FRAC_PI_2, 1.2, 2.0, -FRAC_PI_2];

/// A blend's ask of some edges by its size.
type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

/// A bore: where it meets the edge's line in `x`, its axis' `y`, its radius and its lean along the
/// edge in degrees.
#[derive(Clone, Copy)]
struct Bore {
    x: f64,
    y: f64,
    r: f64,
    lean: f64,
}

const fn bore(x: f64) -> Bore {
    Bore {
        x,
        y: 2.0,
        r: 5.0,
        lean: 0.0,
    }
}

impl Bore {
    /// The gap in the edge's line, half its length.
    fn half(self) -> f64 {
        (self.r * self.r - self.y * self.y).sqrt() / fmath::cos(self.lean.to_radians())
    }

    /// The solid, its seam `seam` round from the edge's direction.
    fn solid(self, seam: f64) -> Brep {
        let (s, c) = (self.lean.to_radians(), self.lean.to_radians());
        let (s, c) = (fmath::sin(s), fmath::cos(c));
        let (u, v) = (fmath::cos(seam), fmath::sin(seam));
        let at = frame(
            [self.x - 40.0 * s, self.y, 15.0 - 40.0 * c],
            [s, 0.0, c],
            [u * c, v, -u * s],
        );
        with_cx(|cx| {
            scx_make::cylinder(&at, mm(self.r), mm(80.0), cx)
                .unwrap()
                .body
        })
    }
}

/// The block less the bores, in their order.
fn bored(bores: &[Bore], seam: f64) -> Brep {
    bores
        .iter()
        .fold(block([0.0; 3], [70.0, 25.0, 15.0]), |b, o| {
            cut(&b, &o.solid(seam))
        })
}

/// The middle of `e` in its own parameter, and its ends.
fn places(b: &Brep, e: EdgeId) -> [Point3; 3] {
    let edge = b.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("a collapsed edge");
    };
    let [p, q] = edge.ends().map(|v| b.vertex(v).unwrap().point());
    [p, curve.point(interval.mid()), q]
}

/// The pieces of the upper front edge, left to right.
fn pieces(b: &Brep) -> Vec<EdgeId> {
    let mut on: Vec<(f64, EdgeId)> = b
        .edges()
        .map(scx_brep::Edge::id)
        .map(|e| (places(b, e)[1], e))
        .filter(|(m, _)| m.y.abs() < 1e-9 && (m.z - 15.0).abs() < 1e-9)
        .map(|(m, e)| (m.x, e))
        .collect();
    on.sort_by(|a, b| a.0.total_cmp(&b.0));
    on.into_iter().map(|x| x.1).collect()
}

fn blended(case: &str, b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Blended {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = scx_blend::blend_with(b, asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &done.done.body);
    done
}

/// The new edges of the blend that `pick` leads to: those on a face it made. (An edge nobody picked
/// lies on none.)
fn leads(done: &Blended, pick: EdgeId) -> Vec<EdgeId> {
    let out = &done.done.body;
    let made = |e: &EdgeId| {
        let edge = out.edge(*e).unwrap();
        edge.fins()
            .any(|f| done.made.iter().any(|m| m.face() == f.face))
    };
    let mut to = done.done.changes.edges.kept(pick);
    to.retain(made);
    to.sort_unstable();
    to
}

/// The run of edges at one place: that the edges join end to end from `ends[0]` to `ends[1]`,
/// through a point at each of `by`.
fn runs(case: &str, b: &Brep, edges: &[EdgeId], ends: [[f64; 3]; 2], by: &[[f64; 3]]) {
    let near = |p: Point3, q: [f64; 3]| p.distance(p3(q)) < 1e-6;
    let mut loose: Vec<Point3> = Vec::new();
    for [p, _, q] in edges.iter().map(|e| places(b, *e)) {
        for x in [p, q] {
            match loose.iter().position(|y| y.distance(x) < 1e-6) {
                Some(i) => drop(loose.swap_remove(i)),
                None => loose.push(x),
            }
        }
    }
    assert!(
        loose.len() == 2 && ends.iter().all(|e| loose.iter().any(|p| near(*p, *e))),
        "{case}: from {loose:?}, not {ends:?}"
    );
    for q in by {
        let on = edges.iter().any(|e| {
            let EdgeShape::Curve { curve, interval } = b.edge(*e).unwrap().shape() else {
                return false;
            };
            (0..=4000).any(|i| {
                curve
                    .point(interval.evaluate(f64::from(i) / 4000.0))
                    .distance(p3(*q))
                    < 2e-2
            })
        });
        assert!(on, "{case}: not by {q:?}");
    }
}

/// What a chamfer of 8 takes off one piece that ends at a bore of radius 5 about `y = 2`, `long`
/// from its far end to the bore's axis.
fn beside(long: f64) -> f64 {
    let half = 12.5 * (FRAC_PI_2 + fmath::asin(0.4)) + 21.0_f64.sqrt();
    32.0 * long - (6.0 * half - 21.0 * 21.0_f64.sqrt() / 3.0)
}

/// The block of the issue: the left and the right of three pieces chamfered by 8, the middle one
/// not. Each leads to its own end, whichever bore was made first, whichever piece is named first and
/// wherever the bores' seams lie, and each new face is of its own piece.
#[test]
fn two_pieces_with_one_left_between_lead_to_their_own_ends() {
    let want = 2.0 * beside(20.0);
    assert!((want - 991.818_175).abs() < 1e-6);
    let half = bore(20.0).half();
    for (order, seam) in [[20.0, 50.0], [50.0, 20.0]]
        .into_iter()
        .flat_map(|o| SEAMS.map(|s| (o, s)))
    {
        let body = bored(&order.map(bore), seam);
        let [left, _, right] = pieces(&body)[..] else {
            panic!("not three pieces");
        };
        for (picks, apart) in [
            ([left, right], false),
            ([right, left], false),
            ([left, right], true),
        ] {
            for proofs in MODES {
                let case = format!("{order:?} seam {seam} {picks:?} apart {apart} {proofs:?}");
                let asks = if apart {
                    picks.map(|e| chamfer_ask(vec![e], 8.0)).to_vec()
                } else {
                    vec![chamfer_ask(picks.to_vec(), 8.0)]
                };
                let done = blended(&case, &body, &asks, proofs);
                let out = &done.done.body;
                let took = vol(&body) - vol(out);
                assert!((took - want).abs() < 1e-6, "{case}: {took}, not {want}");
                for (pick, c, to) in [(left, 20.0, -half), (right, 50.0, half)] {
                    let own = leads(&done, pick);
                    let ends = [[c + to, 0.0, 7.0], [c, 8.0, 15.0]];
                    runs(&case, out, &own, ends, &[[c, 7.0, 14.0]]);
                    let faces = done.made.iter().filter(|m| m.edge() == pick);
                    let faces: Vec<_> = faces.map(scx_blend::MadeFace::face).collect();
                    assert_eq!(faces.len(), 1, "{case}: the faces along {pick:?}");
                    for e in own {
                        let mut on = out.edge(e).unwrap().fins().map(|f| f.face);
                        assert!(on.any(|f| faces.contains(&f)), "{case}: {e:?} on the other");
                    }
                }
            }
        }
    }
}

/// Whether the blend of size `d` goes on past the bore.
fn passes(o: Bore, d: f64) -> bool {
    d > o.y + o.r
}

/// The picks that should lead to a new edge of the blend at one of the `bores` (left to right, the
/// pieces between them `picked` or not), from the bores alone: on a bore's wall or on the flat end in
/// the plane of its axis, those of its two pieces that are picked, and where the blend stops at the
/// bore the one on whose side the edge lies. `None` for an edge at no bore. `up` is the way into the
/// blend's section across the edge, 1 in the block and -1 at a foot.
fn beside_bore(
    at: [Point3; 3],
    bores: &[Bore],
    picked: &[bool],
    (d, up): (f64, f64),
) -> Option<Vec<usize>> {
    for (i, o) in bores.iter().enumerate() {
        let (s, c) = (o.lean.to_radians(), o.lean.to_radians());
        let (s, c) = (fmath::sin(s), fmath::cos(c));
        // how far past the plane through the axis, and beside the axis
        let past = at.map(|p| (p.x - o.x) * c - (p.z - 15.0) * s);
        let off = at.map(|p| p.y * up - o.y);
        let wall = (0..3).all(|j| (fmath::hypot(past[j], off[j]) - o.r).abs() < 1e-6);
        let flat = past.iter().all(|x| x.abs() < 1e-6);
        if !(wall || flat) {
            continue;
        }
        let mut own: Vec<usize> = (i..=i + 1).filter(|j| picked[*j]).collect();
        if own.len() == 2 && !passes(*o, d) {
            own = vec![if past[1] < 0.0 { i } else { i + 1 }];
        }
        return Some(own);
    }
    None
}

/// Blends the `picked` pieces of the edge the `bores` part, and asks of every new edge at a bore that
/// the pieces that lead to it are those [`beside_bore`] tells; and of the edges along the blend, that a
/// piece leads to none wholly past a bore at its end.
fn leads_right(
    case: &str,
    body: &Brep,
    bores: &[Bore],
    picked: &[bool],
    (ask, d, up): (Ask, f64, f64),
) {
    let all = pieces(body);
    assert_eq!(all.len(), picked.len(), "{case}");
    let picks: Vec<EdgeId> = all
        .iter()
        .zip(picked)
        .filter(|x| *x.1)
        .map(|x| *x.0)
        .collect();
    for proofs in MODES {
        let case = format!("{case} {picked:?} {proofs:?}");
        let done = blended(&case, body, &[ask(picks.clone(), d)], proofs);
        let out = &done.done.body;
        let to: Vec<Vec<EdgeId>> = all
            .iter()
            .zip(picked)
            .map(|(e, on)| if *on { leads(&done, *e) } else { vec![] })
            .collect();
        let made: BTreeSet<_> = done.made.iter().map(scx_blend::MadeFace::face).collect();
        let mut seen = BTreeSet::new();
        for e in out.edges() {
            let on = e.fins().filter(|f| made.contains(&f.face)).count();
            // not between two of its faces, nor a seam of one
            if on != 1 {
                continue;
            }
            let at = places(out, e.id());
            let got: Vec<usize> = (0..to.len()).filter(|i| to[*i].contains(&e.id())).collect();
            if let Some(want) = beside_bore(at, bores, picked, (d, up)) {
                assert_eq!(got, want, "{case}: {at:?}");
                seen.extend(want);
            }
        }
        let want: BTreeSet<usize> = (0..picked.len()).filter(|i| picked[*i]).collect();
        assert_eq!(seen, want, "{case}: a piece without a new edge at a bore");
    }
}

/// The edge parted by two or three bores, all pieces or some of them picked, in the bores' both
/// orders and with their seams in several places. A bore the blend passes beside lends the edge
/// across it to both its pieces and to no other; at one it stops at each piece has its own side.
#[test]
fn an_edge_across_an_opening_comes_from_the_piece_on_each_side() {
    let wide = Bore {
        r: 9.0,
        ..bore(50.0)
    };
    let three = [bore(15.0), bore(35.0), bore(55.0)];
    let cases: &[(&[Bore], &[&[bool]])] = &[
        (&[bore(30.0)], &[&[true, true]]),
        (
            &[bore(20.0), bore(50.0)],
            &[&[true; 3], &[true, false, true]],
        ),
        (&[bore(20.0), wide], &[&[true; 3]]),
        (
            &three,
            &[
                &[true; 4],
                &[true, true, false, true],
                &[true, false, true, true],
                &[false, true, false, true],
            ],
        ),
    ];
    for (bores, picks) in cases {
        for (i, seam) in SEAMS.into_iter().enumerate() {
            let mut order = bores.to_vec();
            if i % 2 == 1 {
                order.reverse();
            }
            let body = bored(&order, seam);
            for picked in *picks {
                let case = format!("{} bores, seam {seam}", bores.len());
                leads_right(&case, &body, bores, picked, (chamfer_ask, 8.0, 1.0));
            }
        }
    }
}

/// The same with bores that lean along the edge, the same way and towards each other: the plane
/// between two pieces leans with the bore. In the last case what lies beside the middle piece at the
/// foot of the chamfer is beside the left one at the edge.
#[test]
fn the_pieces_part_where_a_leaning_bore_does() {
    let lean = |x, r, lean| Bore { x, y: 2.0, r, lean };
    for (bores, d) in [
        ([lean(20.0, 5.0, 30.0), lean(50.0, 5.0, 30.0)], 8.0),
        ([lean(20.0, 5.0, 30.0), lean(50.0, 5.0, -30.0)], 8.0),
        ([lean(20.0, 5.0, -30.0), lean(50.0, 9.0, 30.0)], 8.0),
        ([lean(20.0, 3.0, 45.0), lean(34.0, 3.0, 45.0)], 6.0),
        ([lean(20.0, 3.0, 45.0), lean(34.0, 6.5, 45.0)], 6.0),
    ] {
        for seam in [0.0, FRAC_PI_2, 2.0] {
            let body = bored(&bores, seam);
            let case = format!("leaning {} {} seam {seam}", bores[0].lean, bores[1].lean);
            leads_right(&case, &body, &bores, &[true; 3], (chamfer_ask, d, 1.0));
            if passes(bores[1], d) {
                let picked = [true, false, true];
                leads_right(&case, &body, &bores, &picked, (chamfer_ask, d, 1.0));
            }
        }
    }
}

/// A round, and a chamfer at a wall's foot, where the blend adds and the bores go through the shelf
/// and the wall.
#[test]
fn a_round_and_a_blend_at_a_foot_part_so_too() {
    let bores = [bore(20.0), bore(50.0)];
    for seam in [0.0, FRAC_PI_2, 2.0] {
        let body = bored(&bores, seam);
        let shelf = block([0.0, -20.0, 15.0], [70.0, 45.0, 10.0]);
        let whole = union(&block([0.0; 3], [70.0, 25.0, 15.0]), &shelf);
        let under = bores.iter().fold(whole, |b, o| {
            let at = frame(
                [o.x, -o.y, -20.0],
                [0.0, 0.0, 1.0],
                [fmath::cos(seam), fmath::sin(seam), 0.0],
            );
            cut(
                &b,
                &with_cx(|cx| scx_make::cylinder(&at, mm(o.r), mm(80.0), cx).unwrap().body),
            )
        });
        for picked in [[true; 3], [true, false, true]] {
            let case = format!("seam {seam}");
            leads_right(&case, &body, &bores, &picked, (round_ask, 8.0, 1.0));
            leads_right(&case, &under, &bores, &picked, (chamfer_ask, 8.0, -1.0));
        }
    }
}

/// The left piece in two parts, which meet at a vertex 8 from the corner, both picked: only the part
/// that ends at the bore leads to the new edges there.
#[test]
fn a_part_that_ends_short_of_the_opening_leads_to_nothing_there() {
    for (picked, seam) in [[true; 3], [true, false, true]]
        .into_iter()
        .flat_map(|p| [0.0, FRAC_PI_2].map(|s| (p, s)))
    {
        let body = bored(&[bore(20.0), bore(50.0)], seam);
        let left = pieces(&body)[0];
        let EdgeShape::Curve { curve, interval } = body.edge(left).unwrap().shape() else {
            panic!("a collapsed edge");
        };
        let along = curve.point(interval.max()).x - curve.point(interval.min()).x;
        let t = interval.min() + (8.0 - curve.point(interval.min()).x) * interval.length() / along;
        let body = with_cx(|cx| scx_local::split_edge(&body, left, t, cx).unwrap().done.body);
        let [far, near, middle, right] = pieces(&body)[..] else {
            panic!("not four pieces");
        };
        let mut picks = vec![far, near, right];
        if picked[1] {
            picks.push(middle);
        }
        for proofs in MODES {
            let case = format!("in two parts, {picked:?} seam {seam} {proofs:?}");
            let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
            let out = &done.done.body;
            assert_eq!(leads(&done, far), [], "{case}");
            let half = bore(20.0).half();
            let to = if picked[1] {
                [20.0 + half, 0.0, 7.0]
            } else {
                [20.0, 8.0, 15.0]
            };
            let ends = [[20.0 - half, 0.0, 7.0], to];
            runs(&case, out, &leads(&done, near), ends, &[[20.0, 7.0, 14.0]]);
            assert!(!leads(&done, right).is_empty(), "{case}");
        }
    }
}

/// Two slots 3 deep and a bore between them: the chamfer runs on under the first slot and ends at the
/// bore; past the second only the last piece is picked. The first slot's floor and walls meet the blend in
/// three edges, which are both pieces'. A new edge along the blend comes from the faces it lies on; where
/// it names a piece too, it is one that it lies along.
#[test]
fn the_edges_along_the_blend_go_with_the_pieces_they_run_along() {
    let slot = |x: f64| block([x - 4.0, -1.0, 12.0], [8.0, 40.0, 10.0]);
    let bored = bored(&[bore(35.0)], 0.0);
    let body = cut(&cut(&bored, &slot(20.0)), &slot(50.0));
    let [first, second, _, last] = pieces(&body)[..] else {
        panic!("not four pieces");
    };
    let half = bore(0.0).half();
    for proofs in MODES {
        let case = format!("two slots and a bore {proofs:?}");
        let picks = vec![first, second, last];
        let done = blended(&case, &body, &[chamfer_ask(picks, 8.0)], proofs);
        let out = &done.done.body;
        let to = [first, second, last].map(|e| leads(&done, e));
        let has = |i: usize, p: [f64; 3], q: [f64; 3]| {
            to[i].iter().any(|e| {
                let [a, _, b] = places(out, *e);
                let is = |x: Point3, y: [f64; 3]| x.distance(p3(y)) < 1e-6;
                (is(a, p) && is(b, q)) || (is(a, q) && is(b, p))
            })
        };
        let rail = |x: f64| [x, 8.0, 15.0];
        let foot = |x: f64| [x, 0.0, 7.0];
        let under = |x: f64| [x, 5.0, 12.0];
        // what is asked: the edge, and whether it is the first's, the second's, the last's
        for (p, q, own) in [
            (rail(16.0), under(16.0), [true, true, false]),
            (under(16.0), under(24.0), [true, true, false]),
            (under(24.0), rail(24.0), [true, true, false]),
            (rail(0.0), rail(16.0), [true, false, false]),
            (rail(24.0), rail(35.0), [false, true, false]),
            (foot(0.0), foot(35.0 - half), [true, true, false]),
            (foot(35.0 - half), [35.0, 7.0, 14.0], [false, true, false]),
            (foot(54.0), foot(70.0), [false, false, true]),
            (rail(54.0), rail(70.0), [false, false, true]),
        ] {
            let got = [0, 1, 2].map(|i| has(i, p, q));
            // along the edge both ends have its height or its depth
            if p[1..] == q[1..] && p[2] != 12.0 {
                assert!(
                    got.iter().zip(own).all(|(got, own)| own || !got),
                    "{case}: {p:?} to {q:?}: {got:?}"
                );
            } else {
                assert_eq!(got, own, "{case}: {p:?} to {q:?}");
            }
        }
    }
}

/// A disc's rim in three arcs, by three upright bites of radius 5 whose axes lie 28 from its own: each
/// arc leads to the two bites it ends at, and not to the third. The bites stand apart evenly, and
/// close together, where one arc is longer than half the rim. A chamfer of 8 runs on past them; past a
/// bite of radius 9 it does not, and each arc has its own side there.
#[test]
fn the_arcs_of_a_rim_lead_to_the_openings_they_end_at() {
    let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 30.0, 15.0);
    for (turns, wide) in [
        ([0.0, 120.0, 240.0], 5.0),
        ([10.0, 130.0, 250.0], 9.0),
        ([-45.0, 0.0, 40.0], 5.0),
    ] {
        let turns = turns.map(f64::to_radians);
        for seam in [0.0, FRAC_PI_2, PI] {
            let axis = turns.map(|t| [28.0 * fmath::cos(t), 28.0 * fmath::sin(t)]);
            let radius = [5.0, wide, 5.0];
            let body = axis
                .iter()
                .zip(radius)
                .fold(disc.clone(), |b, ([x, y], r)| {
                    let (s, c) = (fmath::sin(seam), fmath::cos(seam));
                    let at = frame([*x, *y, -5.0], [0.0, 0.0, 1.0], [c, s, 0.0]);
                    let bite =
                        with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(30.0), cx).unwrap().body);
                    cut(&b, &bite)
                });
            // the arcs of the upper rim, by the bites they end at
            let arcs: Vec<(EdgeId, BTreeSet<usize>)> = body
                .edges()
                .map(|e| (e.id(), places(&body, e.id())))
                .filter(|(_, at)| {
                    at.iter().all(|p| {
                        (fmath::hypot(p.x, p.y) - 30.0).abs() < 1e-6 && (p.z - 15.0).abs() < 1e-9
                    })
                })
                .map(|(e, [p, _, q])| {
                    (
                        e,
                        [p, q]
                            .into_iter()
                            .filter_map(|p| bite(p, axis, radius))
                            .collect(),
                    )
                })
                .collect();
            let picks: Vec<EdgeId> = arcs.iter().map(|a| a.0).collect();
            for proofs in MODES {
                let case = format!("{turns:?} {wide} seam {seam} {proofs:?}");
                let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
                let out = &done.done.body;
                let to: Vec<Vec<EdgeId>> = picks.iter().map(|e| leads(&done, *e)).collect();
                let mut seen = 0;
                for e in out.edges().map(scx_brep::Edge::id) {
                    let at = places(out, e);
                    let on = at.map(|p| bite(p, axis, radius));
                    let blend = at
                        .iter()
                        .all(|p| (fmath::hypot(p.x, p.y) + p.z - 37.0).abs() < 1e-6);
                    let ([Some(i), Some(j), Some(k)], true) = (on, blend) else {
                        continue;
                    };
                    assert!(i == j && j == k, "{case}");
                    seen += 1;
                    let mut want: Vec<EdgeId> = arcs
                        .iter()
                        .filter(|a| a.1.contains(&i))
                        .map(|a| a.0)
                        .collect();
                    if radius[i] > 6.0 {
                        // the arc on the same side of the plane through both axes
                        let side = |p: Point3| axis[i][0] * p.y - axis[i][1] * p.x > 0.0;
                        want.retain(|a| {
                            let [p, _, q] = places(&body, *a);
                            let end = [p, q]
                                .into_iter()
                                .find(|p| bite(*p, axis, radius) == Some(i));
                            end.is_some_and(|p| side(p) == side(at[1]))
                        });
                        assert_eq!(want.len(), 1, "{case}");
                    }
                    let got: Vec<EdgeId> = picks
                        .iter()
                        .zip(&to)
                        .filter(|x| x.1.contains(&e))
                        .map(|x| *x.0)
                        .collect();
                    assert_eq!(got, want, "{case}: at bite {i}");
                }
                assert!(seen >= 3, "{case}: {seen} edges");
            }
        }
    }
}

/// The bite whose wall `p` lies on.
fn bite(p: Point3, axis: [[f64; 2]; 3], radius: [f64; 3]) -> Option<usize> {
    (0..3).find(|i| {
        let [x, y] = axis[*i];
        (fmath::hypot(p.x - x, p.y - y) - radius[*i]).abs() < 1e-6
    })
}

/// Many openings along one edge, all pieces picked: each new edge at a bore comes from the piece on
/// either side of it alone, and telling them apart is on the call's allowance: a hundredth more than the
/// work reported is enough, and a part of it ends the call.
#[test]
fn a_comb_of_bores_pays_for_telling_its_pieces_apart() {
    let comb = |n: u32| {
        let whole = block([0.0; 3], [14.0 * f64::from(n) + 14.0, 25.0, 15.0]);
        (1..=n).fold(whole, |b, i| cut(&b, &bore(14.0 * f64::from(i)).solid(0.0)))
    };
    let within = |b: &Brep, picks: &[EdgeId], budget: Option<u64>| {
        let doc = Document::default();
        let settings = budget.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = chamfer_ask(picks.to_vec(), 8.0);
        scx_blend::blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
    };
    for n in [2, 7] {
        let body = comb(n);
        let picks = pieces(&body);
        assert_eq!(picks.len(), n as usize + 1);
        let done = within(&body, &picks, None).unwrap();
        sound("comb", &done.done.body);
        for (i, &pick) in picks.iter().enumerate() {
            let at = |e: &EdgeId| {
                let x = places(&done.done.body, *e).map(|p| p.x);
                // the bore it lies on; an edge along the piece lies between two
                let near = |x: f64| (x / 14.0).round();
                let on = near(x[1]);
                x.iter()
                    .all(|x| (x - 14.0 * on).abs() < 5.0 + 1e-6)
                    .then_some(on as usize)
            };
            let bores: BTreeSet<usize> = leads(&done, pick).iter().filter_map(at).collect();
            let want = [i, i + 1]
                .into_iter()
                .filter(|b| (1..=n as usize).contains(b));
            let own: BTreeSet<usize> = bores
                .into_iter()
                .filter(|b| (1..=n as usize).contains(b))
                .collect();
            assert_eq!(own, want.collect(), "{n} bores, piece {i}");
        }
        let work = done.done.report.work;
        // the report leaves out a few units that were asked for before the blend
        let enough = work + work / 100;
        assert!(
            within(&body, &picks, Some(enough)).is_ok(),
            "{n} bores: {work}"
        );
        for part in [2, 5, 10] {
            let e = within(&body, &picks, Some(work * (part - 1) / part)).unwrap_err();
            assert!(
                matches!(e, InsertError::Exhausted(_)),
                "{n} bores, {part}: {e:?}"
            );
        }
    }
}
