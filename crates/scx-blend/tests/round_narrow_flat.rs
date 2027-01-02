// Written for solidcorex. Apache-2.0.
//! Two rounds on the edges of a narrow flat, beside a face narrower than they are (row `PF13149`).
//! While both fit on the flat each keeps the narrow face's far edge or its own section; from the size
//! where they meet there on, one round takes the flat, rests on that far edge and touches the wall
//! across, as a round of the corner drawn without the flat does.
//!
//! The truth is the outline's: what a round takes is a polygon less the segment of its circle.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::sc::{edge_at, extrude_in, extrude_xy, frame, mm, polygon, vol};
use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

type P = [f64; 2];

const HIGH: f64 = 20.0;
/// The flat from the wall `x = 0` to the narrow face, and that face's far end.
const B: P = [0.0, 3.5];
const C: P = [1.1, 0.9];
const D: P = [2.3, 0.3];
/// The corner: where the flat meets the wall and the narrow face, and that face's far end.
type At = [P; 3];
const AT: At = [B, C, D];

/// The part's outline: the wall `x = b[0]` above `b`, the flat from `b` to [`C`], the narrow face to `d`.
fn outline(b: P, d: P) -> Vec<P> {
    let right = [[3.6, 0.0], [25.0, 0.0], [25.0, 25.0], [b[0], 25.0]];
    right.into_iter().chain([b, C, d]).collect()
}

fn area(points: &[P]) -> f64 {
    let n = points.len();
    let twice: f64 = (0..n)
        .map(|i| (points[i], points[(i + 1) % n]))
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum();
    0.5 * twice.abs()
}

/// The segment of a circle of radius `r` over the chord from `p` to `q`.
fn segment(p: P, q: P, r: f64) -> f64 {
    let half = fmath::asin(0.5 * fmath::hypot(p[0] - q[0], p[1] - q[1]) / r);
    0.5 * r * r * (2.0 * half - fmath::sin(2.0 * half))
}

/// Where the one round touches the wall: `d` is `h` in from it, the axis `r`.
fn on_wall(b: P, d: P, r: f64) -> P {
    let h = d[0] - b[0];
    [b[0], d[1] + (h * (2.0 * r - h)).sqrt()]
}

/// What the one round of radius `r` through `d` takes.
fn one([b, c, d]: At, r: f64) -> f64 {
    let foot = on_wall(b, d, r);
    area(&[foot, b, c, d]) - segment(foot, d, r)
}

/// The length of the flat, how far from `c` along it the round there touches it that keeps `d`, and how
/// far from `b` the round of radius `s` on the wall does.
fn bands([b, c, d]: At, r: f64, s: f64) -> [f64; 3] {
    let long = fmath::hypot(b[0] - c[0], b[1] - c[1]);
    let u = [(b[0] - c[0]) / long, (b[1] - c[1]) / long];
    let to = [d[0] - c[0], d[1] - c[1]];
    let (along, deep) = (
        to[0] * u[0] + to[1] * u[1],
        (to[0] * u[1] - to[1] * u[0]).abs(),
    );
    let kept = along + (deep * (2.0 * r - deep)).sqrt();
    // the turn from the wall to the flat
    let turn = fmath::atan2(-u[0], u[1]);
    [long, kept, s * fmath::tan(0.5 * turn)]
}

/// What the two rounds take that both fit: `r` at `c`, which keeps `d`, and `s` at `b`.
fn two(at: At, r: f64, s: f64) -> f64 {
    let [b, c, d] = at;
    let [long, kept, wall] = bands(at, r, s);
    let on_flat = [
        c[0] + (b[0] - c[0]) * kept / long,
        c[1] + (b[1] - c[1]) * kept / long,
    ];
    let half = fmath::atan2(wall, s);
    area(&[on_flat, c, d]) - segment(on_flat, d, r) + s * (wall - s * half)
}

fn part(points: &[P], nets: bool) -> Brep {
    let b = extrude_xy(polygon(points), Vec::new(), 0.0, HIGH);
    if !nets {
        return b;
    }
    let all: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    scx_bodyq::nurbs_twin_of(&b, &all).unwrap().body
}

fn upright(b: &Brep, p: P) -> EdgeId {
    edge_at(b, [p[0], p[1], 0.5 * HIGH])
}

struct Made {
    body: Brep,
    said: Vec<(Entity, WarningKind)>,
}

/// `picks` rounded in one call, the result a clean solid.
fn rounded(
    b: &Brep,
    picks: &[(EdgeId, f64)],
    overflow: EdgeOverflow,
    proofs: Proofs,
) -> Result<Made, InsertError> {
    let asks: Vec<BlendAsk> = picks
        .iter()
        .map(|&(e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(b, &asks, &opts, &mut cx)?.done;
    let full = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
    assert!(full.is_clean(), "{picks:?} {proofs:?}: {full:?}");
    let said = (done.report.warnings.iter())
        .map(|w| (w.entity, w.kind))
        .filter(|(_, k)| {
            matches!(
                k,
                WarningKind::PickNotHonoured { .. } | WarningKind::FeatureRemoved { .. }
            )
        })
        .collect();
    Ok(Made {
        body: done.body,
        said,
    })
}

/// Whether an upright edge of `b` stands at `p`.
fn stands(b: &Brep, p: P) -> bool {
    b.edges().any(|e| {
        [e.start().point(), e.end().point()]
            .iter()
            .all(|q| fmath::hypot(q.x - p[0], q.y - p[1]) < 1e-6)
    })
}

/// What is wrong with the pair `r` at `c` and `s` at `b` on `solid`, whose untouched volume is `whole`.
fn wrong(solid: &Brep, whole: f64, at: At, [r, s]: [f64; 2], proofs: Proofs) -> Vec<String> {
    let mut out = Vec::new();
    let [b, c, d] = at;
    let [long, kept, wall] = bands(at, r, s);
    // where the bands take the flat exactly both rounds fit
    let meet = kept + wall > long + 1e-9;
    let took = if meet {
        one(at, r.max(s))
    } else {
        two(at, r, s)
    };
    let picks = [(upright(solid, c), r), (upright(solid, b), s)];
    for picks in [picks, [picks[1], picks[0]]] {
        let what = format!("{r} and {s}, {proofs:?}, first {:?}", picks[0].0);
        let made = match rounded(solid, &picks, EdgeOverflow::KeepEdges, proofs) {
            Ok(made) => made,
            Err(e) => {
                out.push(format!("{what}: {e:.160}"));
                continue;
            }
        };
        let got = vol(&made.body);
        if (got - (whole - HIGH * took)).abs() > 1e-5 {
            out.push(format!("{what}: {got:.9}, not {:.9}", whole - HIGH * took));
        }
        // the far edge stays, and the feet stand where the outline has them
        if !stands(&made.body, d) || (meet && !stands(&made.body, on_wall(b, d, r.max(s)))) {
            out.push(format!("{what}: an edge is not where it should be"));
        }
        let gone = made.said.iter().any(|(_, k)| {
            matches!(
                k,
                WarningKind::FeatureRemoved {
                    how: Removal::Rounded
                }
            )
        });
        let past = made.said.iter().any(|(_, k)| {
            matches!(
                k,
                WarningKind::PickNotHonoured {
                    why: NotHonoured::EdgeRolledPast
                }
            )
        });
        if gone != meet || past {
            out.push(format!("{what}: said {:?}", made.said));
        }
    }
    out
}

fn sizes() -> impl Iterator<Item = f64> {
    (16..=40).map(|i| 0.25 * f64::from(i)).chain([12.0])
}

/// Every size from 4 to 10 in quarters, and 12: on planes and on nets, in both modes and both orders.
#[test]
fn two_equal_rounds_run_on_into_one_that_keeps_the_far_edge() {
    let points = outline(B, D);
    let whole = HIGH * area(&points);
    let mut bad = Vec::new();
    for nets in [false, true] {
        let solid = part(&points, nets);
        for r in sizes() {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                bad.extend(wrong(&solid, whole, AT, [r, r], proofs));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The size at which the two rounds meet on the flat.
fn meeting() -> f64 {
    let over = |r: f64| {
        let [long, kept, wall] = bands(AT, r, r);
        kept + wall - long
    };
    let (mut low, mut high) = (4.0, 6.0);
    for _ in 0..60 {
        let mid = 0.5 * (low + high);
        if over(mid) > 0.0 {
            high = mid;
        } else {
            low = mid;
        }
    }
    low
}

/// Where the two meet as one circle neither the volume nor the wall's foot jumps.
#[test]
fn nothing_jumps_where_two_rounds_become_one() {
    let points = outline(B, D);
    let whole = HIGH * area(&points);
    let low = meeting();
    assert!((low - 5.02).abs() < 0.01, "{low}");
    assert!((one(AT, low) - two(AT, low, low)).abs() < 1e-9);
    let solid = part(&points, false);
    let mut bad = Vec::new();
    for by in [-1e-2, -1e-3, 1e-3, 1e-2] {
        bad.extend(wrong(
            &solid,
            whole,
            AT,
            [low + by, low + by],
            Proofs::Sample,
        ));
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// So close to the size where they meet that what is left of the flat is about the resolution wide, or
/// thinner: every size builds, and the volume is the outline's.
#[test]
fn no_size_is_refused_beside_the_one_where_they_meet() {
    let points = outline(B, D);
    let whole = HIGH * area(&points);
    let solid = part(&points, false);
    let mut bad = Vec::new();
    for by in [
        -1e-4, -3e-5, -1e-5, -1e-6, -1e-8, 0.0, 1e-8, 1e-6, 1e-5, 1e-4,
    ] {
        let r = meeting() + by;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let picks = [(upright(&solid, C), r), (upright(&solid, B), r)];
            match rounded(&solid, &picks, EdgeOverflow::KeepEdges, proofs) {
                Ok(made) => {
                    let took = if by < 0.0 { two(AT, r, r) } else { one(AT, r) };
                    let off = vol(&made.body) - (whole - HIGH * took);
                    if off.abs() > 1e-5 {
                        bad.push(format!("{by:e} {proofs:?}: off by {off:e}"));
                    }
                }
                Err(e) => bad.push(format!("{by:e} {proofs:?}: {e:.160}")),
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The one round is the round of the corner drawn without the flat.
#[test]
fn the_corner_drawn_without_the_flat_gets_the_same_round() {
    // the line of the narrow face meets the wall at (0, 1.45)
    let sharp = [
        [3.6, 0.0],
        [25.0, 0.0],
        [25.0, 25.0],
        [0.0, 25.0],
        [0.0, 1.45],
        D,
    ];
    let (drawn, flat) = (part(&sharp, false), part(&outline(B, D), false));
    for r in [6.0, 9.0, 12.0] {
        // alone, and with the top edge of the wall rounded in the same call
        for top in [None, Some(1.0)] {
            let keep = EdgeOverflow::KeepEdges;
            let with = |b: &Brep, picks: &[P]| {
                let ups = picks.iter().map(|&p| (upright(b, p), r));
                let all: Vec<_> = top
                    .map(|t| (edge_at(b, [0.0, 15.0, HIGH]), t))
                    .into_iter()
                    .chain(ups)
                    .collect();
                rounded(b, &all, keep, Proofs::Sample).unwrap().body
            };
            let (lone, pair) = (with(&drawn, &[[0.0, 1.45]]), with(&flat, &[C, B]));
            let (a, b) = (vol(&lone), vol(&pair));
            assert!((a - b).abs() < 1e-8, "{r}: {a} and {b}");
            assert_eq!(lone.faces().len(), pair.faces().len(), "{r}");
        }
    }
}

/// Longer and shorter flats, and a narrower face beside them.
#[test]
fn other_flats_beside_other_narrow_faces() {
    let mut bad = Vec::new();
    // on the line of the flat, 26 down for 11 along
    let on_line = |x: f64| [x, 0.9 + (1.1 - x) * 26.0 / 11.0];
    for (b, d) in [(on_line(-0.9), D), (on_line(0.5), D), (B, [1.7, 0.6])] {
        let points = outline(b, d);
        let solid = part(&points, false);
        for r in [4.0, 5.0, 6.0, 7.5, 9.0, 12.0, 16.0] {
            // past the narrow face's own reach: a round of 4 at the shortest is
            bad.extend(wrong(
                &solid,
                HIGH * area(&points),
                [b, C, d],
                [r, r],
                Proofs::Sample,
            ));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The wall across is narrow too: the round rests on the narrow face's far edge while its foot is on
/// the wall, whose own far edge at (0, 6) it does not reach.
#[test]
fn a_wall_that_ends_past_the_foot_is_no_hindrance() {
    let points = [
        [3.6, 0.0],
        [25.0, 0.0],
        [25.0, 25.0],
        [3.0, 25.0],
        [0.0, 6.0],
        B,
        C,
        D,
    ];
    let mut bad = Vec::new();
    for nets in [false, true] {
        let solid = part(&points, nets);
        for r in [4.0, 5.0, 6.0, 7.5, 8.0] {
            bad.extend(wrong(
                &solid,
                HIGH * area(&points),
                AT,
                [r, r],
                Proofs::Sample,
            ));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Unlike rounds stay two while both fit, and are one at the larger radius where they meet (ruled
/// 12-14), the smaller pick named.
#[test]
fn unlike_rounds_are_one_only_where_they_meet() {
    let points = outline(B, D);
    let solid = part(&points, false);
    let mut bad = Vec::new();
    for pair in [
        [4.0, 6.0],
        [6.0, 2.0],
        [6.0, 4.0],
        [4.0, 8.0],
        [9.0, 3.0],
        [8.0, 9.0],
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            bad.extend(wrong(&solid, HIGH * area(&points), AT, pair, proofs));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    let (c, b) = (upright(&solid, C), upright(&solid, B));
    let made = rounded(
        &solid,
        &[(c, 6.0), (b, 4.0)],
        EdgeOverflow::KeepEdges,
        Proofs::Sample,
    );
    let named = made.unwrap().said.iter().any(|&(on, k)| {
        on == Entity::Edge(b)
            && matches!(k, WarningKind::PickNotHonoured {
                why: NotHonoured::CornerAtLarger { by, .. }
            } if by == c)
    });
    assert!(named);
}

/// Two sizes however near are unlike: the round has the larger, whichever pick's face it rests on, and the
/// smaller is named.
#[test]
fn of_two_sizes_nearly_equal_the_larger_is_built() {
    let points = outline(B, D);
    let whole = HIGH * area(&points);
    for nets in [false, true] {
        let solid = part(&points, nets);
        let (c, b) = (upright(&solid, C), upright(&solid, B));
        for more in [1e-6, 6e-6] {
            for (large, small) in [(b, c), (c, b)] {
                for picks in [[large, small], [small, large]] {
                    let picks = picks.map(|e| (e, if e == large { 6.0 + more } else { 6.0 }));
                    let keep = EdgeOverflow::KeepEdges;
                    let made = rounded(&solid, &picks, keep, Proofs::Sample).unwrap();
                    let off = vol(&made.body) - (whole - HIGH * one(AT, 6.0 + more));
                    // the round of 6 is off by 8.1e-6 at the first
                    assert!(off.abs() < 1e-6, "{nets} {more:e} {picks:?}: {off:e}");
                    let named: Vec<_> = (made.said.iter())
                        .filter_map(|&(on, k)| match k {
                            WarningKind::PickNotHonoured {
                                why: NotHonoured::CornerAtLarger { by, .. },
                            } => Some((on, by)),
                            _ => None,
                        })
                        .collect();
                    assert_eq!(named, [(Entity::Edge(small), large)], "{nets} {more:e}");
                }
            }
        }
    }
}

/// Where the two bands take the flat exactly both rounds are built, on planes and on nets of them: unlike
/// radii change the volume by some 20 there. A millionth to either side each has its own answer.
#[test]
fn the_switch_is_at_one_size_on_planes_and_on_nets() {
    // the flat 3.125 long; the far edge 0.75 short of the pick along it and 1 deep, so the round of 5 comes
    // 3 - 0.75 far, and that of 2.625 on the wall a third of itself
    let at: At = [[0.0, 3.5], [1.875, 1.0], [3.125, 1.0]];
    let exact = [[25.0, 2.0], [25.0, 25.0], [0.0, 25.0], at[0], at[1], at[2]];
    let mut cases = vec![(exact.to_vec(), at, [5.0, 2.625])];
    for r in [4.5, 6.0, 8.0] {
        let [long, kept, wall] = bands(AT, r, 1.0);
        cases.push((outline(B, D), AT, [r, (long - kept) / wall]));
    }
    let mut bad = Vec::new();
    for (points, at, [r, s]) in cases {
        let whole = HIGH * area(&points);
        assert!(HIGH * (one(at, r.max(s)) - two(at, r, s)).abs() > 7.0);
        for nets in [false, true] {
            let solid = part(&points, nets);
            for by in [-1e-6, 0.0, 1e-6] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let found = wrong(&solid, whole, at, [r, s + by], proofs);
                    bad.extend(found.iter().map(|w| format!("nets {nets}, {by:e}: {w}")));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Where a part stands and how its uprights are stored.
#[derive(Clone, Copy)]
struct Stand<'a> {
    nets: bool,
    /// The frame's origin along x, and its turn about y.
    x: f64,
    turn: f64,
    /// The extrusion's start and height.
    from: f64,
    high: f64,
    /// The uprights that run the other way.
    turned: &'a [P],
    /// How far up the far edge is split in two.
    split: Option<f64>,
    proofs: Proofs,
}

impl Stand<'_> {
    const HOME: Self = Self {
        nets: false,
        x: 0.0,
        turn: 0.0,
        from: 0.0,
        high: HIGH,
        turned: &[],
        split: None,
        proofs: Proofs::Sample,
    };
}

/// `solid` with its edge `e` split at the part `at` of its length.
fn split_at(solid: &Brep, e: EdgeId, at: f64) -> Brep {
    let edge = solid.edge(e).unwrap();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("no line")
    };
    let doc = Document::default();
    let t = interval.min() + at * (interval.max() - interval.min());
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_local::split_edge(solid, e, t, &mut cx)
        .unwrap()
        .done
        .body
}

/// The flat 3.125 long whose bands of 5 and 2.625 take it exactly
/// (`the_switch_is_at_one_size_on_planes_and_on_nets`) as `stand` says: what is wrong with 5 at `C` and 2.625
/// and each of `more` at `B`, in both orders. Every size above 0 overlaps, so it gives the one round of 5 and
/// names the other pick; 0 and below give two and no warning.
fn wrong_at(stand: Stand<'_>, more: &[f64]) -> Vec<String> {
    let Stand {
        nets,
        x,
        turn,
        from,
        high,
        turned,
        split,
        proofs,
    } = stand;
    let at: At = [[0.0, 3.5], [1.875, 1.0], [3.125, 1.0]];
    let outline = [[25.0, 2.0], [25.0, 25.0], [0.0, 25.0], at[0], at[1], at[2]];
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let f = frame([x, 0.0, 0.0], [s, 0.0, c], [c, 0.0, -s]);
    let mut solid = extrude_in(&f, polygon(&outline), Vec::new(), from, from + high);
    if nets {
        let all: Vec<_> = solid.faces().map(scx_brep::Face::id).collect();
        solid = scx_bodyq::nurbs_twin_of(&solid, &all).unwrap().body;
    }
    let mid = from + 0.5 * high;
    let find = |b: &Brep, p: P| edge_at(b, [x + p[0] * c + mid * s, p[1], mid * c - p[0] * s]);
    if let Some(up) = split {
        solid = split_at(&solid, find(&solid, at[2]), up / high);
    }
    let mut draft = solid.edit();
    for &p in turned {
        draft.turn_edge(find(&solid, p));
    }
    let solid = draft.finish(&Document::default()).unwrap().0;
    let (at_c, at_b) = (find(&solid, at[1]), find(&solid, at[0]));
    let mut out = Vec::new();
    for &by in more {
        let took = if by > 0.0 {
            one(at, 5.0)
        } else {
            two(at, 5.0, 2.625 + by)
        };
        let picks = [(at_c, 5.0), (at_b, 2.625 + by)];
        for picks in [picks, [picks[1], picks[0]]] {
            let what = format!(
                "{proofs:?}, nets {nets}, x {x:e}, {turn} {from:e} {high:e}, {turned:?}, split {split:?}, \
                 {by:e}, first {:?}",
                picks[0].0
            );
            let made = match rounded(&solid, &picks, EdgeOverflow::KeepEdges, proofs) {
                Ok(made) => made,
                Err(e) => {
                    out.push(format!("{what}: {e:.160}"));
                    continue;
                }
            };
            // the two bodies are 1 apart per mm of height; the outline is some 100 round, its corners held to
            // the rounding of their place where the part leans, and a round on nets is traced to 5e-6, over
            // arcs 6 long
            let traced = if nets { 3e-5 } else { 1e-7 };
            let known = traced + 100.0 * f64::EPSILON * (from * s + x.abs());
            let off = vol(&made.body) / high - (area(&outline) - took);
            if off.abs() > known {
                out.push(format!("{what}: off by {off:e} per mm"));
            }
            let named = made.said.iter().any(|&(on, k)| {
                on == Entity::Edge(at_b)
                    && matches!(k, WarningKind::PickNotHonoured {
                        why: NotHonoured::CornerAtLarger { by, .. }
                    } if by == at_c)
            });
            if named != (by > 0.0) || (by <= 0.0 && !made.said.is_empty()) {
                out.push(format!("{what}: said {:?}", made.said));
            }
        }
    }
    out
}

/// On a tall part an edge that runs the other way has its first point at the far end: the section is read at
/// one height all the same, so the switch stays where it is.
#[test]
fn the_switch_does_not_move_with_an_edge_s_direction() {
    let (b, c, d) = ([0.0, 3.5], [1.875, 1.0], [3.125, 1.0]);
    let mut bad = Vec::new();
    for nets in [false, true] {
        for high in [1e4, 1e5, 1e6] {
            for turned in [&[][..], &[d], &[c], &[b], &[c, d]] {
                let more = [-1e-6, 0.0, 1e-6, 1e-4, 1e-3];
                let at = Stand {
                    nets,
                    high,
                    turned,
                    ..Stand::HOME
                };
                bad.extend(wrong_at(at, &more));
            }
        }
        // leaning, where the height does count in the section's coordinates
        for turned in [&[][..], &[d]] {
            let more = [-1e-6, 0.0, 1e-6, 1e-4];
            let at = Stand {
                nets,
                turn: 0.372,
                high: 1e4,
                turned,
                ..Stand::HOME
            };
            bad.extend(wrong_at(at, &more));
        }
    }
    for (nets, turned) in [
        (false, &[][..]),
        (false, &[d]),
        (false, &[c]),
        (false, &[c, d]),
        (true, &[]),
        (true, &[d]),
        (true, &[c]),
    ] {
        let more = [-1e-6, 0.0, 1e-6, 1e-4];
        let at = Stand {
            turn: 0.372,
            high: 1e6,
            nets,
            turned,
            ..Stand::HOME
        };
        bad.extend(wrong_at(at, &more));
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Nor with the part's place along its edges.
#[test]
fn the_switch_does_not_move_with_the_place_along_the_edges() {
    let mut bad = Vec::new();
    for nets in [false, true] {
        for from in [0.0, 1e3, 1e5, 1e7] {
            let more = [-1e-6, 0.0, 1e-6, 1e-4];
            let at = Stand {
                nets,
                from,
                ..Stand::HOME
            };
            bad.extend(wrong_at(at, &more));
        }
        // leaning, the place is in the section's own coordinates and rounds them
        for from in [1e4, 1e6] {
            let at = Stand {
                nets,
                turn: 0.372,
                from,
                ..Stand::HOME
            };
            bad.extend(wrong_at(at, &[-1e-6, 0.0, 1e-6]));
        }
        // a millionth is less than those are known to there
        let at = Stand {
            nets,
            turn: 0.372,
            from: 1e8,
            ..Stand::HOME
        };
        bad.extend(wrong_at(at, &[-1e-6, 1e-5]));
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Nor with the part's place across its edges: up to 1000 km out an overlap of a thirtieth of a thousandth is
/// one round.
#[test]
fn the_switch_does_not_move_with_the_place_across_the_edges() {
    let mut bad = Vec::new();
    for nets in [false, true] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (x, more) in [
                (5e3_f64, &[-1e-6, 0.0, 1e-6, 1e-4][..]),
                (8e6, &[-1e-6, 1e-6, 2e-6, 1e-4]),
                (9e6, &[-1e-6, 1e-6]),
                (-9e6, &[-1e-6, 1e-6]),
                (5e8, &[-1e-4, 0.0, 1e-4, 1e-3]),
                (1e9, &[-1e-4, 0.0, 1e-4, 1e-3]),
                (-1e9, &[-1e-4, 0.0, 1e-4, 1e-3]),
            ] {
                // 500 km out the march along a net stalls, which is no matter of the switch
                if nets && x.abs() > 1e8 {
                    continue;
                }
                let at = Stand {
                    nets,
                    x,
                    proofs,
                    ..Stand::HOME
                };
                bad.extend(wrong_at(at, more));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Ten thousand km out, where stored numbers are 2e-6 apart, an overlap of 2e-5 is not told from contact and is
/// refused by name, beside a narrow face and beside a wide one.
#[test]
fn an_overlap_the_coordinates_cannot_tell_is_refused_by_name() {
    let x = 1e10;
    for (d, large, small) in [([3.125, 1.0], 5.0, 2.625), ([10.0, 1.0], 5.0, 1.875)] {
        let outline = [
            [25.0, 2.0],
            [25.0, 25.0],
            [0.0, 25.0],
            [0.0, 3.5],
            [1.875, 1.0],
            d,
        ];
        let f = frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let solid = extrude_in(&f, polygon(&outline), Vec::new(), 0.0, HIGH);
        let find = |p: P| edge_at(&solid, [x + p[0], p[1], 0.5 * HIGH]);
        let (c, b) = (find([1.875, 1.0]), find([0.0, 3.5]));
        let picks = [(c, large), (b, small + 6e-5)];
        for picks in [picks, [picks[1], picks[0]]] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let made = rounded(&solid, &picks, EdgeOverflow::KeepEdges, proofs);
                let Err(InsertError::FlatTouch { mut edges, .. }) = made else {
                    panic!("{d:?} {picks:?}: {:?}", made.err());
                };
                edges.sort();
                let mut both = [b, c];
                both.sort();
                assert_eq!(edges, both, "{d:?}");
            }
        }
    }
}

/// Nor with a short piece at an end of the far edge, whichever way the pick beside it runs: the section may
/// stand at the far end from that piece.
#[test]
fn the_switch_does_not_move_with_a_short_piece_of_the_far_edge() {
    let c = [1.875, 1.0];
    let mut bad = Vec::new();
    for nets in [false, true] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (x, high) in [
                (0.0, HIGH),
                (1e3, HIGH),
                (5e3, HIGH),
                (1e4, HIGH),
                (0.0, 2e4),
                (0.0, 1e5),
            ] {
                for up in [5e-5, high - 5e-5] {
                    for turned in [&[][..], &[c]] {
                        let at = Stand {
                            nets,
                            x,
                            high,
                            turned,
                            split: Some(up),
                            proofs,
                            ..Stand::HOME
                        };
                        bad.extend(wrong_at(at, &[-1e-6, 0.0, 1e-6, 1e-4, 1e-3]));
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Nor with a leaning part's height, on planes and on nets: the plane read from a long net leans off the net's
/// own corners by more than the coordinates are rounded by, so the two sides are read from their corners.
#[test]
fn the_switch_does_not_move_with_the_height_of_a_leaning_net() {
    let (b, c, d) = ([0.0, 3.5], [1.875, 1.0], [3.125, 1.0]);
    let mut bad = Vec::new();
    for nets in [false, true] {
        for turn in [0.372, 0.6131, 0.785, 1.226] {
            for high in [1e3, 1e4, 1e5] {
                for (turned, split) in [
                    (&[][..], None),
                    (&[b, c], None),
                    (&[b, c], Some(7.3e-5)),
                    (&[c, d], Some(high - 7.3e-5)),
                ] {
                    let at = Stand {
                        nets,
                        turn,
                        high,
                        turned,
                        split,
                        ..Stand::HOME
                    };
                    bad.extend(wrong_at(at, &[-1e-4, -1e-6, 0.0, 1e-6, 1e-4]));
                }
            }
        }
        let at = Stand {
            nets,
            turn: 0.6131,
            high: 1e5,
            turned: &[b, c],
            split: Some(7.3e-5),
            proofs: Proofs::Prove,
            ..Stand::HOME
        };
        bad.extend(wrong_at(at, &[-1e-6, 0.0, 1e-6, 1e-4]));
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The same on a corner whose faces are both wide: rounds of 5 and 1.875 take the flat of 3.125 exactly, and a
/// long leaning net gives two of them as its planes do.
#[test]
fn an_ordinary_corner_on_a_long_leaning_net_keeps_two_rounds_that_fit() {
    let at: At = [[0.0, 3.5], [1.875, 1.0], [10.0, 1.0]];
    let outline = [[25.0, 2.0], [25.0, 25.0], [0.0, 25.0], at[0], at[1], at[2]];
    // what a round of `r` takes where half the turn has the tangent `t`
    let took = |r: f64, t: f64| r * r * (t - fmath::atan(t));
    let flat = 0.5 * 1.875 * 2.5;
    let mut bad = Vec::new();
    for nets in [false, true] {
        for (turn, high) in [(0.0_f64, HIGH), (0.372, 1e5), (0.6131, 1e5), (0.785, 1e4)] {
            let (s, c) = (fmath::sin(turn), fmath::cos(turn));
            let f = frame([0.0; 3], [s, 0.0, c], [c, 0.0, -s]);
            let mut solid = extrude_in(&f, polygon(&outline), Vec::new(), 0.0, high);
            if nets {
                let all: Vec<_> = solid.faces().map(scx_brep::Face::id).collect();
                solid = scx_bodyq::nurbs_twin_of(&solid, &all).unwrap().body;
            }
            let mid = 0.5 * high;
            let find = |p: P| edge_at(&solid, [p[0] * c + mid * s, p[1], mid * c - p[0] * s]);
            let (at_c, at_b) = (find(at[1]), find(at[0]));
            for by in [-1e-6, 0.0, 1e-6, 1e-4] {
                let r = 1.875 + by;
                let off = if by > 0.0 {
                    took(5.0, 1.0) - flat
                } else {
                    took(5.0, 0.5) + took(r, 1.0 / 3.0)
                };
                let picks = [(at_c, 5.0), (at_b, r)];
                for picks in [picks, [picks[1], picks[0]]] {
                    let what = format!("nets {nets}, {turn}, {high:e}, {by:e}");
                    match rounded(&solid, &picks, EdgeOverflow::KeepEdges, Proofs::Sample) {
                        Ok(made) => {
                            let off = vol(&made.body) / high - (area(&outline) - off);
                            let one = made.said.iter().any(|&(on, _)| on == Entity::Edge(at_b));
                            if off.abs() > if nets { 3e-5 } else { 1e-7 } || one != (by > 0.0) {
                                bad.push(format!("{what}: off by {off:e}, {:?}", made.said));
                            }
                        }
                        Err(e) => bad.push(format!("{what}: {e:.160}")),
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Rolling past, asked for by name, keeps the two rounds that both roll past the far edge.
#[test]
fn rolling_past_is_as_it_was() {
    let solid = part(&outline(B, D), false);
    for picks in [[C, B], [B, C]] {
        let picks = picks.map(|p| (upright(&solid, p), 9.0));
        let made = rounded(&solid, &picks, EdgeOverflow::RollPast, Proofs::Sample).unwrap();
        // the outline cut by the lines touching either circle: 12406.771717
        assert!((vol(&made.body) - 12_406.771_717).abs() < 1e-5);
        assert_eq!(made.body.faces().len(), 9);
        assert!(!stands(&made.body, D));
    }
}

/// So do two unlike ones there (row `PF14577`): the one on the narrow face, shorter than the flat, runs past
/// that face's far edge by itself. The volumes are those built before that row.
#[test]
fn rolling_past_a_narrow_face_keeps_two_unlike_rounds() {
    let solid = part(&outline(B, D), false);
    for (r, s, want) in [
        (9.0, 7.0, 12_408.084_4),
        (9.0, 5.0, 12_409.069_7),
        (12.0, 9.0, 12_392.375_7),
    ] {
        let picks = [(upright(&solid, C), r), (upright(&solid, B), s)];
        for picks in [picks, [picks[1], picks[0]]] {
            let made = rounded(&solid, &picks, EdgeOverflow::RollPast, Proofs::Sample).unwrap();
            let is = vol(&made.body);
            assert!((is - want).abs() < 1e-4, "{r}/{s}: {is}");
            assert_eq!(made.body.faces().len(), 9, "{r}/{s}");
        }
    }
}

/// A pick far away changes nothing at the corner, nor does the mirrored part.
#[test]
fn a_distant_pick_and_a_mirror_change_nothing() {
    let points = outline(B, D);
    let solid = part(&points, false);
    let far = [25.0, 25.0];
    let mirrored: Vec<P> = points.iter().rev().map(|p| [25.0 - p[0], p[1]]).collect();
    let other = part(&mirrored, false);
    for r in [4.0, 6.0, 9.0] {
        let [long, kept, wall] = bands(AT, r, r);
        let took = if kept + wall > long {
            one(AT, r)
        } else {
            two(AT, r, r)
        };
        let left = HIGH * (area(&points) - took);
        let keep = EdgeOverflow::KeepEdges;
        let picks = [
            (upright(&solid, far), 5.0),
            (upright(&solid, C), r),
            (upright(&solid, B), r),
        ];
        let got = vol(&rounded(&solid, &picks, keep, Proofs::Sample).unwrap().body);
        let square = 25.0 * (1.0 - std::f64::consts::FRAC_PI_4);
        assert!((got - (left - HIGH * square)).abs() < 1e-5, "{r}: {got}");
        let picks = [C, B].map(|p| (upright(&other, [25.0 - p[0], p[1]]), r));
        let got = vol(&rounded(&other, &picks, keep, Proofs::Sample).unwrap().body);
        assert!(
            (got - left).abs() < 1e-5,
            "{r}, mirrored: {got}, not {left}"
        );
    }
}

/// The narrow face ends at an inside corner: the round rests on it all the same.
#[test]
fn an_inside_corner_past_the_narrow_face_holds_the_round() {
    let points = [
        [2.3, -6.0],
        [25.0, -6.0],
        [25.0, 25.0],
        [0.0, 25.0],
        B,
        C,
        D,
    ];
    let solid = part(&points, false);
    let mut bad = Vec::new();
    for r in [4.0, 5.0, 6.0, 7.5, 9.0, 12.0] {
        bad.extend(wrong(
            &solid,
            HIGH * area(&points),
            AT,
            [r, r],
            Proofs::Sample,
        ));
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The far edge or a pick in two pieces, split at half height, is the edge it was.
#[test]
fn an_edge_in_two_pieces_is_one_edge() {
    let points = outline(B, D);
    let solid = part(&points, false);
    for (p, r) in [D, C, B]
        .into_iter()
        .flat_map(|p| [[6.0, 6.0], [9.0, 9.0], [3.0, 9.0], [6.0, 4.0]].map(|r| (p, r)))
    {
        let e = upright(&solid, p);
        let split = split_at(&solid, e, 0.5);
        let picks: Vec<_> = [(C, r[0]), (B, r[1])]
            .iter()
            .flat_map(|&(q, r)| {
                let at: &[f64] = if q == p { &[0.25, 0.75] } else { &[0.25] };
                at.iter().map(move |z| ([q[0], q[1], z * HIGH], r))
            })
            .map(|(q, r)| (edge_at(&split, q), r))
            .collect();
        let made = rounded(&split, &picks, EdgeOverflow::KeepEdges, Proofs::Sample);
        let got = vol(&made.unwrap_or_else(|e| panic!("{p:?} {r:?}: {e}")).body);
        let want = HIGH * (area(&points) - one(AT, r[0].max(r[1])));
        assert!((got - want).abs() < 1e-5, "{p:?} {r:?}: {got}, not {want}");
    }
}
