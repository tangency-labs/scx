// Written for solidcorex. Apache-2.0.
//! What the edges nobody picked lead to where a blend runs past an opening (tangency-labs/scx#3373).
//! The opening parts them too, also far from the blend, and each piece leads to what lies on it, whole
//! or cut short, and to no other.
//!
//! The block is 70 x 25 x 15 with upright bores of radius 5 about `y = 2` through its front face, which
//! part the upper front edge (`y = 0`, `z = 15`) and the lower one alike.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendOptions, Blended};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Origin};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Point3;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, cylinder, edge_at, frame, mm, p3, sound, union, vol, with_cx};

pub(crate) const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// Where a bore's seam lies, from the edge's direction: beside the edge, at the top of the run
/// across, near it on either side, and outside the block.
pub(crate) const SEAMS: [f64; 5] = [0.0, FRAC_PI_2, 1.2, 2.0, -FRAC_PI_2];

/// A blend's ask of some edges by its size.
pub(crate) type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

/// Half the gap in the edge's line at a bore of radius 5 about `y = 2`.
pub(crate) fn half() -> f64 {
    21.0_f64.sqrt()
}

/// The block less upright bores of radius 5 about `y = 2`, at each `x` in their order, their seams
/// `seam` round from the edge's direction.
pub(crate) fn bored(at: &[f64], seam: f64) -> Brep {
    let whole = block([0.0; 3], [70.0, 25.0, 15.0]);
    at.iter().fold(whole, |b, x| {
        let to = [fmath::cos(seam), fmath::sin(seam), 0.0];
        let on = frame([*x, 2.0, -25.0], [0.0, 0.0, 1.0], to);
        cut(
            &b,
            &with_cx(|cx| scx_make::cylinder(&on, mm(5.0), mm(80.0), cx).unwrap().body),
        )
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
pub(crate) fn pieces(b: &Brep) -> Vec<EdgeId> {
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

pub(crate) fn blended(case: &str, b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Blended {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = scx_blend::blend_with(b, asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &done.done.body);
    done
}

/// What a blend of 8, a round or a chamfer, takes off one piece that ends at a bore, `long` from its
/// far end to the bore's axis: at each `y` the height it takes over the length left of the piece, up to
/// the bore's wall, `sqrt((7 - y) (y + 3))` before the axis. By Simpson's rule in `t` with
/// `y = 7 sin(t)^2`: a round stands upright at `y = 0` and the wall at `y = 7`, so in `y` the heights
/// and lengths have a root there, which the rule converges slowly at, and in `t` they have none.
fn beside(round: bool, long: f64) -> f64 {
    let across = |t: f64| {
        let (s, c) = (fmath::sin(t), fmath::cos(t));
        let y = 7.0 * s * s;
        let high = if round {
            8.0 - s * (7.0 * (16.0 - y)).sqrt()
        } else {
            8.0 - y
        };
        high * c * (7.0 * (y + 3.0)).sqrt() * 14.0 * s * c
    };
    let n = 1000;
    let step = FRAC_PI_2 / f64::from(n);
    let bore: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else {
                f64::from(2 + 2 * (i % 2))
            };
            weight * across(f64::from(i) * step)
        })
        .sum();
    let section = if round { 64.0 - 16.0 * PI } else { 32.0 };
    section * long - bore * step / 3.0
}

/// The bored block made of its right part first and its left part after, joined at `x`, inside a
/// bore: the names of the pieces on the right come first.
pub(crate) fn right_first(b: &Brep, x: f64) -> Brep {
    let right = cut(b, &block([-50.0; 3], [50.0 + x, 150.0, 150.0]));
    let left = cut(b, &block([x, -50.0, -50.0], [100.0, 150.0, 150.0]));
    let whole = union(&right, &left);
    assert!((vol(&whole) - vol(b)).abs() < 1e-9 * vol(b));
    whole
}

/// That the edge of `b` through `at` leads to the edge of the result there, which ends at `ends`, and
/// to nothing else, and that nothing else leads there: no merge, no split. The same of the ends that
/// are vertices of `b`.
fn itself(case: &str, b: &Brep, done: &Blended, at: [f64; 3], ends: [[f64; 3]; 2]) {
    let (out, changes) = (&done.done.body, &done.done.changes);
    let (was, now) = (edge_at(b, at), edge_at(out, at));
    let [p, _, q] = places(out, now);
    let near = |a: Point3, b: Point3| a.distance(b) < 1e-9;
    let [a, c] = ends.map(p3);
    assert!(
        near(p, a) && near(q, c) || near(p, c) && near(q, a),
        "{case}: {at:?} from {p:?} to {q:?}, not {ends:?}"
    );
    let from: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let from = from
        .into_iter()
        .filter(|e| changes.edges.kept(*e).contains(&now));
    assert_eq!(
        from.collect::<Vec<_>>(),
        [was],
        "{case}: what leads to {at:?}"
    );
    assert_eq!(changes.edges.kept(was), [now], "{case}: where {at:?} leads");
    if let Some(origins) = changes.edges.origins(now) {
        assert_eq!(origins.as_slice(), [Origin::Edge(was)], "{case}: {at:?}");
    }
    let merged = &changes.edges.merged;
    assert!(
        !merged
            .iter()
            .any(|m| m.survivor == now || m.absorbed.contains(&was)),
        "{case}: {at:?} merged"
    );
    let split = &changes.edges.split;
    assert!(
        !split
            .iter()
            .any(|s| s.from == was || s.pieces.contains(&now)),
        "{case}: {at:?} split"
    );
    for v in b.vertices() {
        let Some(now) = out.vertices().find(|w| near(w.point(), v.point())) else {
            continue;
        };
        if [a, c].iter().any(|x| near(*x, v.point())) {
            assert_eq!(
                changes.vertices.kept(v.id()),
                [now.id()],
                "{case}: the end {ends:?}"
            );
            let from = b.vertices().map(scx_brep::Vertex::id);
            let from = from.filter(|v| changes.vertices.kept(*v).contains(&now.id()));
            assert_eq!(
                from.collect::<Vec<_>>(),
                [v.id()],
                "{case}: what leads to the end {ends:?}"
            );
            if let Some(origins) = changes.vertices.origins(now.id()) {
                assert_eq!(
                    origins.as_slice(),
                    [Origin::Vertex(v.id())],
                    "{case}: {ends:?}"
                );
            }
        }
    }
}

/// The block of the issue: both pieces of the upper front edge blended, or one of them, or of the
/// lower one, by a chamfer or a round. The bore parts the front edge at the other height too, which
/// the blend doesn't reach: its pieces and the bore's rim between them keep their names, and so do the
/// upper pieces nobody picked. The bore's own edges, cut short, lead to what is left of them. All of it
/// whichever piece was made first and wherever the bore's seam lies.
#[test]
fn an_edge_the_blend_does_not_reach_keeps_its_name_piece_by_piece() {
    let half = half();
    let (l, r) = (20.0 - half, 20.0 + half);
    // the chamfer in closed form
    let closed = 7.0 * half - 6.0 * (12.5 * (FRAC_PI_2 + fmath::asin(0.4)) + half);
    assert!((beside(false, 20.0) - (32.0 * 20.0 + closed)).abs() < 1e-9);
    for (first, seam) in [false, true]
        .into_iter()
        .flat_map(|f| SEAMS.map(|s| (f, s)))
    {
        let body = bored(&[20.0], seam);
        let body = if first {
            right_first(&body, 20.0)
        } else {
            body
        };
        for (round, z) in [(false, 15.0), (false, 0.0), (true, 15.0)] {
            // the rounds with the seam inside the block and outside it
            if round && ![FRAC_PI_2, -FRAC_PI_2].contains(&seam) {
                continue;
            }
            let ask: Ask = if round { round_ask } else { chamfer_ask };
            let [left, right] = [[8.0, 0.0, z], [47.0, 0.0, z]].map(|p| edge_at(&body, p));
            // the height the blend doesn't reach, and where it ends on the front
            let (far, foot) = (15.0 - z, (z - 8.0).abs());
            for picks in [
                vec![left, right],
                vec![right, left],
                vec![left],
                vec![right],
            ] {
                for proofs in MODES {
                    let case = format!("{first} seam {seam} {round} z {z} {picks:?} {proofs:?}");
                    let done = blended(&case, &body, &[ask(picks.clone(), 8.0)], proofs);
                    let took = vol(&body) - vol(&done.done.body);
                    let long = |e: &EdgeId| if *e == left { 20.0 } else { 50.0 };
                    let want: f64 = picks.iter().map(|e| beside(round, long(e))).sum();
                    assert!((took - want).abs() < 1e-6, "{case}: {took}, not {want}");
                    let is = |at, ends| itself(&case, &body, &done, at, ends);
                    is([8.0, 0.0, far], [[0.0, 0.0, far], [l, 0.0, far]]);
                    is([47.0, 0.0, far], [[r, 0.0, far], [70.0, 0.0, far]]);
                    is([20.0, 7.0, far], [[l, 0.0, far], [r, 0.0, far]]);
                    let near_far = 7.5 + (far - 7.5) * 0.9;
                    for (x, own) in [(l, left), (r, right)] {
                        let end = if picks.contains(&own) { foot } else { z };
                        is([x, 0.0, near_far], [[x, 0.0, far], [x, 0.0, end]]);
                    }
                    if !picks.contains(&left) {
                        is([8.0, 0.0, z], [[0.0, 0.0, z], [l, 0.0, z]]);
                    }
                    if !picks.contains(&right) {
                        is([47.0, 0.0, z], [[r, 0.0, z], [70.0, 0.0, z]]);
                    }
                }
            }
        }
    }
}

/// Two bores, so three pieces above and three below; the bores in either order, and all three pieces
/// picked, the outer two or the middle one.
#[test]
fn an_edge_two_openings_part_keeps_its_name_piece_by_piece() {
    let half = half();
    let ends = [
        [0.0, 20.0 - half],
        [20.0 + half, 45.0 - half],
        [45.0 + half, 70.0],
    ];
    for (order, first) in [[20.0, 45.0], [45.0, 20.0]]
        .into_iter()
        .flat_map(|o| [None, Some(20.0), Some(45.0)].map(|f| (o, f)))
    {
        for seam in [0.0, FRAC_PI_2] {
            let body = bored(&order, seam);
            let body = first.map_or_else(|| body.clone(), |x| right_first(&body, x));
            let all = pieces(&body);
            assert_eq!(all.len(), 3);
            for picked in [&[0, 1, 2][..], &[0, 2], &[1]] {
                for proofs in MODES {
                    let case = format!("{order:?} {first:?} seam {seam} {picked:?} {proofs:?}");
                    let picks: Vec<EdgeId> = picked.iter().map(|i| all[*i]).collect();
                    let done = blended(&case, &body, &[chamfer_ask(picks, 8.0)], proofs);
                    for (i, [a, b]) in ends.into_iter().enumerate() {
                        let mid = 0.5 * (a + b);
                        let to = |z: f64| [[a, 0.0, z], [b, 0.0, z]];
                        itself(&case, &body, &done, [mid, 0.0, 0.0], to(0.0));
                        if !picked.contains(&i) {
                            itself(&case, &body, &done, [mid, 0.0, 15.0], to(15.0));
                        }
                    }
                    for x in [20.0, 45.0] {
                        let rim = [[x - half, 0.0, 0.0], [x + half, 0.0, 0.0]];
                        itself(&case, &body, &done, [x, 7.0, 0.0], rim);
                    }
                }
            }
        }
    }
}

/// A piece the same call cuts short at its far end, by the block's corner edge or the lower edge
/// beside it, leads to what is left of it, and the piece past the bore to itself.
#[test]
fn a_piece_cut_short_elsewhere_leads_to_what_is_left_of_it() {
    let half = half();
    let (l, r, d) = (20.0 - half, 20.0 + half, 7.2);
    let ends = [
        ([70.0, 0.0, 7.5], 0.0, 70.0 - d),
        ([70.0, 12.5, 0.0], 0.0, 70.0 - d),
        ([0.0, 12.5, 0.0], d, 70.0),
    ];
    for (first, seam) in [false, true]
        .into_iter()
        .flat_map(|f| [0.0, FRAC_PI_2].map(|s| (f, s)))
    {
        let body = bored(&[20.0], seam);
        let body = if first {
            right_first(&body, 20.0)
        } else {
            body
        };
        for ((other, from, to), proofs) in ends.into_iter().flat_map(|e| MODES.map(|p| (e, p))) {
            let case = format!("{first} seam {seam} {other:?} {proofs:?}");
            let picks = [[8.0, 0.0, 15.0], [47.0, 0.0, 15.0], other];
            let picks = picks.map(|p| edge_at(&body, p)).to_vec();
            let done = blended(&case, &body, &[chamfer_ask(picks, d)], proofs);
            let is = |at, ends| itself(&case, &body, &done, at, ends);
            is([12.0, 0.0, 0.0], [[from, 0.0, 0.0], [l, 0.0, 0.0]]);
            is([40.0, 0.0, 0.0], [[r, 0.0, 0.0], [to, 0.0, 0.0]]);
            is([20.0, 7.0, 0.0], [[l, 0.0, 0.0], [r, 0.0, 0.0]]);
        }
    }
}

/// A bore that leans into the block leaves it through the lower face: its rim there is a whole
/// ellipse, which the filling closes. It keeps its name wherever the bore's seam has it start.
#[test]
fn a_whole_rim_keeps_its_name_wherever_its_seam_lies() {
    let lean = 30.0_f64.to_radians();
    let (s, c) = (fmath::sin(lean), fmath::cos(lean));
    for seam in SEAMS {
        let (u, v) = (fmath::cos(seam), fmath::sin(seam));
        let at = frame(
            [20.0, 2.0 + 40.0 * s, 15.0 - 40.0 * c],
            [0.0, -s, c],
            [u, v * c, v * s],
        );
        let bore = with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(80.0), cx).unwrap().body);
        let body = cut(&block([0.0; 3], [70.0, 25.0, 15.0]), &bore);
        // the rim's leftmost point, off every seam
        let on = [15.0, 2.0 + 15.0 * s / c, 0.0];
        let picks = pieces(&body);
        assert_eq!(picks.len(), 2);
        for proofs in MODES {
            let case = format!("seam {seam} {proofs:?}");
            let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
            let (out, changes) = (&done.done.body, &done.done.changes);
            let (was, now) = (edge_at(&body, on), edge_at(out, on));
            assert_eq!(changes.edges.kept(was), [now], "{case}");
            let mut others = body.edges().map(scx_brep::Edge::id).filter(|e| *e != was);
            assert!(
                !others.any(|e| changes.edges.kept(e).contains(&now)),
                "{case}"
            );
            let front = [[0.0; 3], [70.0, 0.0, 0.0]];
            itself(&case, &body, &done, [35.0, 0.0, 0.0], front);
        }
    }
}

/// The lower rim of a disc with bites through its side, the upper one chamfered by 8 all round: the
/// filled bites make one circle of its arcs, and each arc keeps its name.
#[test]
fn the_arcs_of_the_rim_below_keep_their_names() {
    let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 30.0, 15.0);
    for turns in [
        &[0.0_f64, 120.0, 240.0][..],
        &[-45.0, 0.0, 40.0],
        &[0.0, 180.0],
        &[90.0],
    ] {
        for seam in [0.0, FRAC_PI_2, PI] {
            let (s, c) = (fmath::sin(seam), fmath::cos(seam));
            let body = turns.iter().fold(disc.clone(), |b, t| {
                let t = t.to_radians();
                let at = [28.0 * fmath::cos(t), 28.0 * fmath::sin(t), -5.0];
                let at = frame(at, [0.0, 0.0, 1.0], [c, s, 0.0]);
                let bite =
                    with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(30.0), cx).unwrap().body);
                cut(&b, &bite)
            });
            // the arcs of a rim, by their middles and ends
            let arcs = |z: f64| -> Vec<[Point3; 3]> {
                let all = body.edges().map(|e| places(&body, e.id()));
                let on = |p: &Point3| (fmath::hypot(p.x, p.y) - 30.0).abs() < 1e-6 && p.z == z;
                all.filter(|at| at.iter().all(on)).collect()
            };
            let picks: Vec<EdgeId> = arcs(15.0)
                .iter()
                .map(|a| edge_at(&body, a[1].to_array()))
                .collect();
            assert_eq!(picks.len(), turns.len());
            for proofs in MODES {
                let case = format!("{turns:?} seam {seam} {proofs:?}");
                let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
                let below = arcs(0.0);
                assert_eq!(below.len(), turns.len());
                for [p, mid, q] in below {
                    let ends = [p, q].map(Point3::to_array);
                    itself(&case, &body, &done, mid.to_array(), ends);
                }
            }
        }
    }
}
