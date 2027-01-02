// Written for solidcorex. Apache-2.0.
//! A round and a chamfer in one call, on the two edges of one flat, where the chamfer takes the
//! flat whole and the round's picked edge with it (row `PF13219`).
//!
//! Each belongs to the edge that was picked, so the body is the part less what each takes of it
//! alone. The round was put on the edge the chamfer left on the wall, which nobody picked. Where the
//! round went first and the chamfer's foot passed it, the chamfer leaned over along the round.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::sc::{arc, common, edge_at, extrude_xy, line, mm, p2, vol, with_cx};
use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeOverflow, InsertError, Size, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_surface::blend::Section;

type P = [f64; 2];
const HIGH: f64 = 20.0;
/// The two picked corners of [`OWN`], 2.823 apart.
const NEAR: P = [1.1, 0.9];
const WALL: P = [0.0, 3.5];
const OWN: [P; 7] = [
    [3.6, 0.0],
    [25.0, 0.0],
    [25.0, 25.0],
    [0.0, 25.0],
    WALL,
    NEAR,
    [2.3, 0.3],
];
const BAR: [P; 4] = [[0.0, 0.0], [50.0, 0.0], [50.0, 20.0], [0.0, 20.0]];

fn prism(outline: &[P]) -> Brep {
    let next = outline.iter().cycle().skip(1);
    let lines = outline.iter().zip(next).map(|(&a, &b)| line(a, b));
    extrude_xy(lines.collect(), vec![], 0.0, HIGH)
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn step(a: P, u: P, t: f64) -> P {
    [a[0] + t * u[0], a[1] + t * u[1]]
}
fn unit(a: P, b: P) -> P {
    let l = fmath::hypot(b[0] - a[0], b[1] - a[1]);
    [(b[0] - a[0]) / l, (b[1] - a[1]) / l]
}

/// The volume of the prism on `outline` with the corner `chamfer` cut `c` back along both sides and
/// the corner `round` rounded `r`, each on the part as it is, where the round's flat side is used up:
/// the outline is walked from the round's foot on its other side to the chamfer's end on its own
/// other side, and the arc and the chamfer's line close it where they cross.
fn by_hand(outline: &[P], (chamfer, c): (P, f64), (round, r): (P, f64)) -> f64 {
    let n = outline.len();
    let at = |p: P| outline.iter().position(|&q| q == p).unwrap();
    let (i, j) = (at(chamfer), at(round));
    // `on`: from the round away from the chamfer, by `s` places
    let s = if (i + 1) % n == j { 1 } else { n - 1 };
    let away = outline[(j + s) % n];
    let (u, v) = (unit(round, away), unit(round, chamfer));
    let half = 0.5 * fmath::acos(dot(u, v));
    let foot = step(round, u, r / fmath::tan(half));
    let mid = unit([0.0; 2], [u[0] + v[0], u[1] + v[1]]);
    let centre = step(round, mid, r / fmath::sin(half));
    // the chamfer's line, from its end over the used flat to its end on the chamfer's other side
    let back = outline[(i + n - s) % n];
    let a = step(chamfer, unit(chamfer, round), c);
    let b = step(chamfer, unit(chamfer, back), c);
    let along = unit(a, b);
    // its first crossing with the round's circle past the round's side
    let w = [centre[0] - a[0], centre[1] - a[1]];
    let t = dot(w, along);
    let off2 = dot(w, w) - t * t;
    let x = step(a, along, t - (r * r - off2).sqrt());
    // the part's corners from the arc's foot on, up to where the chamfer's line cuts them off
    let mut walk = vec![foot];
    walk.extend((1..n).map(|k| outline[(j + s * k) % n]));
    let side = |p: P| along[0] * (p[1] - a[1]) - along[1] * (p[0] - a[0]);
    let gone = |&p: &P| side(p) * side(chamfer) > 0.0;
    let k = walk.iter().position(gone).unwrap();
    let (p, q) = (walk[k - 1], walk[k]);
    let mut ring = walk[..k].to_vec();
    ring.push(step(
        p,
        unit(p, q),
        fmath::hypot(q[0] - p[0], q[1] - p[1]) * side(p) / (side(p) - side(q)),
    ));
    ring.push(x);
    let twice: f64 = (0..ring.len())
        .map(|k| {
            let (p, q) = (ring[k], ring[(k + 1) % ring.len()]);
            p[0] * q[1] - p[1] * q[0]
        })
        .sum();
    // the arc bulges out of its chord
    let chord = fmath::hypot(x[0] - foot[0], x[1] - foot[1]);
    let turn = 2.0 * fmath::asin(0.5 * chord / r);
    HIGH * (0.5 * twice.abs() + 0.5 * r * r * (turn - fmath::sin(turn)))
}

#[derive(Clone, Copy, Debug)]
struct Way {
    proofs: Proofs,
    nets: bool,
    round_first: bool,
}
const WAYS: [Way; 4] = [
    Way {
        proofs: Proofs::Sample,
        nets: false,
        round_first: false,
    },
    Way {
        proofs: Proofs::Prove,
        nets: false,
        round_first: true,
    },
    Way {
        proofs: Proofs::Sample,
        nets: true,
        round_first: true,
    },
    Way {
        proofs: Proofs::Prove,
        nets: true,
        round_first: false,
    },
];

fn pair(
    body: &Brep,
    (chamfer, c): (P, f64),
    (round, r): (P, f64),
    way: Way,
) -> Result<Blended, InsertError> {
    let twin;
    let body = if way.nets {
        let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
        twin = scx_bodyq::nurbs_twin_of(body, &all).unwrap().body;
        &twin
    } else {
        body
    };
    let edge = |p: P| vec![edge_at(body, [p[0], p[1], 0.5 * HIGH])];
    let mut asks = vec![
        BlendAsk {
            edges: edge(chamfer),
            size: Size::Chamfer(Chamfer::Equal(mm(c))),
            section: Section::Chord,
        },
        BlendAsk {
            edges: edge(round),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        },
    ];
    if way.round_first {
        asks.reverse();
    }
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(way.proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let options = BlendOptions {
        edge_overflow: EdgeOverflow::KeepEdges,
        ..BlendOptions::default()
    };
    let made = blend_with(body, &asks, &options, &mut cx)?;
    let found = scx_check::check(&made.done.body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "{c} {r} {way:?}: {:?}", found.list);
    Ok(made)
}

/// [`pair`] in every way against [`by_hand`].
fn right(outline: &[P], chamfer: (P, f64), round: (P, f64)) {
    let (body, want) = (prism(outline), by_hand(outline, chamfer, round));
    for way in WAYS {
        let made = pair(&body, chamfer, round, way)
            .unwrap_or_else(|e| panic!("{chamfer:?} {round:?} {way:?}: {e:?}"));
        let v = vol(&made.done.body);
        assert!(
            (v - want).abs() < 2e-6,
            "{chamfer:?} {round:?} {way:?}: {v}, by hand {want}"
        );
    }
}

/// The hand volumes against figures worked out another way: the round as 800 tangents cut off the
/// outline one by one, carried on to none.
#[test]
fn the_volumes_by_hand() {
    for (outline, chamfer, round, want) in [
        (&OWN[..], (NEAR, 3.0), (WALL, 3.0), 12_378.737_694_6),
        (&OWN, (NEAR, 3.6), (WALL, 3.6), 12_357.728_011_1),
        (&OWN, (NEAR, 4.0), (WALL, 4.0), 12_342.589_480_8),
        (&OWN, (WALL, 3.0), (NEAR, 3.0), 12_396.490_946_7),
        (&OWN, (WALL, 3.6), (NEAR, 3.6), 12_382.067_080_5),
        (&BAR, (BAR[0], 22.0), (BAR[3], 5.0), 15_186.837_103_0),
    ] {
        let v = by_hand(outline, chamfer, round);
        assert!((v - want).abs() < 1e-6, "{chamfer:?} {round:?}: {v} {want}");
    }
}

/// The outline of issue 3770, one size for both. From 2.83 the chamfer takes the flat whole. At 3 the
/// round stood on the edge the chamfer left on the wall, 3.221435 short of this volume.
#[test]
fn a_round_whose_edge_a_chamfer_uses_up_stays_on_it() {
    for d in [2.83, 3.0, 3.2, 3.4] {
        right(&OWN, (NEAR, d), (WALL, d));
    }
}

/// From 3.6 on the chamfer also takes both narrow faces whole and ends on the long one behind them
/// (row `PF13048`), over two narrow faces and over three. The round keeps its edge there too.
#[test]
fn a_round_beside_a_chamfer_over_narrow_faces_stays_on_its_edge() {
    let mut three = OWN.to_vec();
    three.splice(..1, [[4.2, 0.0]]);
    three.splice(6.., [[2.0, 0.42], [3.0, 0.1]]);
    for d in [3.6, 3.8, 4.0, 4.4] {
        right(&OWN, (NEAR, d), (WALL, d));
        right(&three, (NEAR, d), (WALL, d));
    }
    right(&OWN, (NEAR, 4.0), (WALL, 6.0));
}

/// The same the other way round: the chamfer at the wall, the round over the narrow face's corner. At
/// 3 the round stood on the chamfer's edge with that face, 4.301798 short.
#[test]
fn the_other_way_round_too() {
    for d in [2.83, 3.0, 3.2, 3.4, 3.6] {
        right(&OWN, (WALL, d), (NEAR, d));
    }
}

/// Unlike sizes: the round is far smaller or larger than the chamfer.
#[test]
fn a_round_of_another_size_stays_on_its_edge() {
    right(&OWN, (NEAR, 3.0), (WALL, 5.0));
    right(&OWN, (WALL, 3.0), (NEAR, 1.5));
}

/// Two parallel faces, 20 apart: a chamfer wider than the side between them, and a round on its other
/// edge.
#[test]
fn a_chamfer_past_a_side_between_parallel_faces() {
    for (c, r) in [(20.5, 5.0), (22.0, 5.0), (22.0, 9.0)] {
        right(&BAR, (BAR[0], c), (BAR[3], r));
    }
}

/// The two blends each alone on the part, intersected.
fn each_alone(body: &Brep, asks: &[BlendAsk], options: &BlendOptions) -> f64 {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut alone = asks.iter().map(|a| {
        let made = blend_with(body, core::slice::from_ref(a), options, &mut cx);
        made.unwrap().done.body
    });
    let (a, b) = (alone.next().unwrap(), alone.next().unwrap());
    drop(alone);
    vol(&common(&a, &b))
}

/// Both orders of `chamfer` and `round` in one call, on `body` and its spline copy, promoted or not:
/// the two alone, intersected.
fn as_each_alone(body: &Brep, (chamfer, c): ([f64; 3], f64), (round, r): ([f64; 3], f64)) {
    let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let twin = scx_bodyq::nurbs_twin_of(body, &all).unwrap().body;
    let options = BlendOptions::default();
    let asks = |body: &Brep| {
        [
            BlendAsk {
                edges: vec![edge_at(body, chamfer)],
                size: Size::Chamfer(Chamfer::Equal(mm(c))),
                section: Section::Chord,
            },
            BlendAsk {
                edges: vec![edge_at(body, round)],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            },
        ]
    };
    let want = each_alone(body, &asks(body), &options);
    for (body, promotes) in [(body, true), (&twin, true), (&twin, false)] {
        for flip in [false, true] {
            let mut asks = asks(body);
            if flip {
                asks.reverse();
            }
            let doc = Document::default();
            let mut settings = Settings::new();
            if !promotes {
                settings = settings.with_geometry_promotion_disabled(true);
            }
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match blend_with(body, &asks, &options, &mut cx) {
                Ok(made) => {
                    let out = made.done.body;
                    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(
                        found.is_clean(),
                        "{c} {r} {promotes} {flip}: {:?}",
                        found.list
                    );
                    let v = vol(&out);
                    assert!(
                        (v - want).abs() < 2e-6,
                        "{c} {r} {promotes} {flip}: {v}, not {want}"
                    );
                }
                // read as the splines they are, the faces may be refused, never built wrong
                Err(e) => assert!(
                    !promotes && matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                    "{c} {r} {flip}: {e:?}"
                ),
            }
        }
    }
}

/// The round is wider than the narrow face beside it and goes first, resting on that face's far edge.
/// The chamfer's foot lies past it on the flat. At 3.7 the body was 38.87 short.
#[test]
fn a_chamfer_past_a_round_that_goes_first_keeps_its_slope() {
    let up = |p: P| [p[0], p[1], 0.5 * HIGH];
    for (c, r) in [(3.7, 3.7), (4.0, 4.0), (2.6, 5.0), (3.0, 8.0)] {
        as_each_alone(&prism(&OWN), (up(WALL), c), (up(NEAR), r));
    }
}

/// The two edges lean towards one another on the flat between them, a plate's top.
#[test]
fn on_a_flat_whose_sides_lean_too() {
    for lean in [0.0, 0.001, 0.1, 0.4] {
        let far = [30.0, 4.0];
        let outline = [[0.0, 0.0], [30.0, 0.0], far, [0.0, 4.0 + lean]];
        let next = outline.iter().cycle().skip(1);
        let lines = outline.iter().zip(next).map(|(&a, &b)| line(a, b));
        let plate = extrude_xy(lines.collect(), vec![], 0.0, 2.0);
        let picks = [[15.0, 0.0, 2.0], [15.0, 4.0 + 0.5 * lean, 2.0]];
        for (c, r) in [(1.5, 3.0), (1.9, 3.0), (1.5, 3.5)] {
            as_each_alone(&plate, (picks[0], c), (picks[1], r));
            as_each_alone(&plate, (picks[1], c), (picks[0], r));
        }
    }
}

/// A chamfer exactly as wide as the side: the picked edge lives on, as the chamfer's own.
#[test]
fn a_chamfer_that_ends_on_the_picked_edge() {
    let body = prism(&BAR);
    let want = by_hand(&BAR, (BAR[0], 20.0), (BAR[3], 5.0));
    let mut built = 0;
    for way in WAYS {
        match pair(&body, (BAR[0], 20.0), (BAR[3], 5.0), way) {
            Ok(made) => {
                built += 1;
                let v = vol(&made.done.body);
                assert!((v - want).abs() < 2e-6, "{way:?}: {v}, by hand {want}");
            }
            Err(e) => assert!(
                matches!(e, InsertError::BandsCross { .. }),
                "{way:?}: {e:?}"
            ),
        }
    }
    assert!(built > 0);
}

/// The part of `ring` at least `by` to the left of its own side from corner `k` of `of`.
fn cut_beside(ring: &[P], of: &[P], k: usize, by: f64) -> Vec<P> {
    let (a, b) = (of[k], of[(k + 1) % of.len()]);
    let u = unit(a, b);
    let side = |p: P| u[0] * (p[1] - a[1]) - u[1] * (p[0] - a[0]) - by;
    let mut out = Vec::new();
    for (&p, &q) in ring.iter().zip(ring.iter().cycle().skip(1)) {
        let (s, t) = (side(p), side(q));
        if s >= 0.0 {
            out.push(p);
        }
        if s * t < 0.0 {
            let f = s / (s - t);
            out.push([p[0] + f * (q[0] - p[0]), p[1] + f * (q[1] - p[1])]);
        }
    }
    out
}

/// The volume of the plate on `outline`, 2 thick, with the top edge from corner `i` chamfered `c` and
/// the one from corner `j` rounded `r`, over 2, so that the round ends on the bottom: its level
/// sections, the outline cut beside each of the two sides, added up by Simpson's rule.
fn by_sections(outline: &[P], (i, c): (usize, f64), (j, r): (usize, f64)) -> f64 {
    let half = |h: f64| (r * r - h * h).max(0.0).sqrt();
    let area = |z: f64| {
        let left = cut_beside(outline, outline, i, (z - (2.0 - c)).max(0.0));
        let left = cut_beside(&left, outline, j, half(r - 2.0) - half(z + r - 2.0));
        let turns = left.iter().zip(left.iter().cycle().skip(1));
        0.5 * turns.map(|(p, q)| p[0] * q[1] - p[1] * q[0]).sum::<f64>()
    };
    // `z = lo + (hi - lo) (1 - (1 - s)^2)` takes the root out of the round's end on the top
    let over = |lo: f64, hi: f64| {
        let n = 4000;
        let at = |k: i32| {
            let b = 1.0 - f64::from(k) / f64::from(n);
            area(lo + (hi - lo) * (1.0 - b * b)) * 2.0 * b * (hi - lo)
        };
        let inner = (1..n).map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * at(k));
        (at(0) + at(n) + inner.sum::<f64>()) / (3.0 * f64::from(n))
    };
    over(0.0, 2.0 - c) + over(2.0 - c, 2.0)
}

/// A plate 2 thick on `outline`, 1.5 off the top edge from corner `i` and a round of 3 on the one from
/// corner `j`: [`by_sections`] in both modes and pick orders, on the plate and its spline copy.
fn plate_right(outline: &[P], i: usize, j: usize) {
    let sides = outline.iter().zip(outline.iter().cycle().skip(1));
    let body = extrude_xy(sides.map(|(&a, &b)| line(a, b)).collect(), vec![], 0.0, 2.0);
    let want = by_sections(outline, (i, 1.5), (j, 3.0));
    let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let twin = scx_bodyq::nurbs_twin_of(&body, &all).unwrap().body;
    let middle = |k: usize| {
        let (a, b) = (outline[k], outline[(k + 1) % outline.len()]);
        [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 2.0]
    };
    for (nets, body) in [(false, &body), (true, &twin)] {
        for (proofs, flip) in [
            (Proofs::Sample, false),
            (Proofs::Sample, true),
            (Proofs::Prove, false),
            (Proofs::Prove, true),
        ] {
            let mut asks = vec![
                BlendAsk {
                    edges: vec![edge_at(body, middle(i))],
                    size: Size::Chamfer(Chamfer::Equal(mm(1.5))),
                    section: Section::Chord,
                },
                BlendAsk {
                    edges: vec![edge_at(body, middle(j))],
                    size: Size::Radius(mm(3.0)),
                    section: Section::Circle,
                },
            ];
            if flip {
                asks.reverse();
            }
            let why = format!("{outline:?} {i} {j} nets {nets} {proofs:?} {flip}");
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{why}: {e:?}"));
            let out = made.done.body;
            let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_clean(), "{why}: {:?}", found.list);
            let v = vol(&out);
            assert!((v - want).abs() < 2e-6, "{why}: {v}, by sections {want}");
        }
    }
}

/// The round's edge on the top runs into the picked line at its narrow end. At the first width
/// rounding puts that end just outside the line, at the second just inside: the first body was
/// 0.242600 short, in both modes.
#[test]
fn a_round_that_ends_on_the_chamfers_line() {
    for (w, want) in [
        (3.046_209_242_345_563, 459.654_135_437),
        (3.046_21, 459.654_180_656),
        (3.046_309_242_345_563, 459.660_103_705),
        (3.046_409_242_345_563, 459.666_071_979),
    ] {
        let outline = [[0.0, 0.0], [30.0, 0.0], [30.0, w], [0.0, w + 12.0]];
        let v = by_sections(&outline, (0, 1.5), (2, 3.0));
        assert!((v - want).abs() < 1e-8, "{w}: {v} {want}");
        plate_right(&outline, 0, 2);
        plate_right(&outline, 2, 0);
    }
}

/// The two edges lean to one another by about 45 degrees and more. At 30.01 the body was 0.062118
/// short.
#[test]
fn at_any_lean() {
    for lean in [29.99, 30.01, 30.1, 31.0, 45.0] {
        let outline = [[0.0, 0.0], [30.0, 0.0], [30.0, 4.0], [0.0, 4.0 + lean]];
        plate_right(&outline, 0, 2);
    }
    plate_right(&[[0.0, 0.0], [30.0, 0.0], [30.0, 5.0], [0.0, 41.0]], 0, 2);
}

/// The side at the narrow end leans outward, and the round comes under the chamfer's foot only past
/// the end of the picked edge. The bodies were 0.083856 and 0.101801 short.
#[test]
fn under_the_foot_only_past_the_edges_end() {
    let outline = |w: f64| [[0.0, 0.0], [30.0, 0.0], [36.0, w], [0.0, w + 12.0]];
    plate_right(&outline(2.4), 0, 2);
    plate_right(&outline(3.0), 2, 0);
}

/// A plate 2 thick, 30 wide and `h` high at its sides, with an arc for its top that rises `s` over
/// them, or dips for `s < 0`; and the arc's middle on the upper face.
fn bowed(h: f64, s: f64) -> (Brep, [f64; 3]) {
    let r = (225.0 + s * s) / (2.0 * s.abs());
    let (half, up) = (fmath::asin(15.0 / r), core::f64::consts::FRAC_PI_2);
    let top = if s > 0.0 {
        arc([15.0, h + s - r], r, up - half, 2.0 * half)
    } else {
        arc([15.0, h + s + r], r, half - up, -2.0 * half)
    };
    let sides = vec![
        line([0.0, 0.0], [30.0, 0.0]),
        line([30.0, 0.0], [30.0, h]),
        top,
        line([0.0, h], [0.0, 0.0]),
    ];
    (extrude_xy(sides, vec![], 0.0, 2.0), [15.0, h + s, 2.0])
}

/// How far a round of 3 on an edge 2 over the bottom, ending there, is into the part at the height `z`.
fn round_at(z: f64) -> f64 {
    8.0_f64.sqrt() - (9.0 - (z + 1.0) * (z + 1.0)).max(0.0).sqrt()
}

/// The volume over `[0, 2]` of the level sections `area`, smooth but for a break at `2 - c` and a root
/// at the bottom end of a round's rise to 2.
fn added_up(c: f64, area: impl Fn(f64) -> f64) -> f64 {
    let over = |lo: f64, hi: f64| {
        let n = 4000;
        let at = |k: i32| {
            let b = 1.0 - f64::from(k) / f64::from(n);
            area(lo + (hi - lo) * (1.0 - b * b)) * 2.0 * b * (hi - lo)
        };
        let inner = (1..n).map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * at(k));
        (at(0) + at(n) + inner.sum::<f64>()) / (3.0 * f64::from(n))
    };
    over(0.0, 2.0 - c) + over(2.0 - c, 2.0)
}

/// The volume of [`bowed`] with the arc's upper edge chamfered `c` and the one at `y = 0` rounded 3: at
/// each height the arc set back along its radius, over the round's line.
fn bowed_by_sections(h: f64, s: f64, c: f64) -> f64 {
    let r = (225.0 + s * s) / (2.0 * s.abs());
    // the area under a circle of radius `q` about the origin from 0 to `x`
    let under = |q: f64, x: f64| {
        let root = (q * q - x * x).max(0.0).sqrt();
        0.5 * (x * root + q * q * fmath::asin((x / q).clamp(-1.0, 1.0)))
    };
    added_up(c, |z| {
        let (set, low) = ((z - (2.0 - c)).max(0.0), round_at(z));
        if s > 0.0 {
            let (q, k) = (r - set, low - (h + s - r));
            let x = (q * q - k * k).max(0.0).sqrt().min(15.0);
            2.0 * (under(q, x) - k * x)
        } else {
            let (q, k) = (r + set, h + s + r - low);
            let x = (q * q - k * k).max(0.0).sqrt().min(15.0);
            2.0 * (k * (15.0 - x) - (under(q, 15.0) - under(q, x)))
        }
    })
}

/// `body` with its edge at `chamfer.0` chamfered by `chamfer.1` and the one at `round` rounded by 3, in both
/// modes and pick orders, on the part to 2e-6 of `want` and on its spline copy to `copies`.
fn plate_makes(
    name: &str,
    body: &Brep,
    chamfer: ([f64; 3], &Size),
    round: [f64; 3],
    (want, copies): (f64, f64),
) {
    let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let twin = scx_bodyq::nurbs_twin_of(body, &all).unwrap().body;
    for (body, near) in [(body, 2e-6), (&twin, copies)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for flip in [false, true] {
                let mut asks = vec![
                    BlendAsk {
                        edges: vec![edge_at(body, chamfer.0)],
                        size: chamfer.1.clone(),
                        section: Section::Chord,
                    },
                    BlendAsk {
                        edges: vec![edge_at(body, round)],
                        size: Size::Radius(mm(3.0)),
                        section: Section::Circle,
                    },
                ];
                if flip {
                    asks.reverse();
                }
                let why = format!("{name} to {near} {proofs:?} {flip}");
                let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
                    .unwrap_or_else(|e| panic!("{why}: {e:?}"));
                let out = made.done.body;
                let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.is_clean(), "{why}: {:?}", found.list);
                let v = vol(&out);
                assert!((v - want).abs() < near, "{why}: {v}, not {want}");
            }
        }
    }
}

fn equal(c: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(c)))
}

/// The chamfered edge is an arc, bent out of the plate or into it (issue 4045). The first two bodies
/// were 0.114990 and 0.013159 short, the others were refused. A chamfer alone beside the spline copy of an
/// arc's wall is up to 0.0001 off by itself, a few millionths of a millimetre over its face.
#[test]
fn a_chamfer_on_an_arc_beside_a_round() {
    for (h, s, want) in [
        (3.5, 4.0, 290.960_934_860),
        (4.0, 2.0, 240.177_342_321),
        (6.0, -2.0, 199.632_659_351),
        (5.0, -1.0, 180.177_506_899),
    ] {
        let v = bowed_by_sections(h, s, 1.5);
        assert!((v - want).abs() < 1e-7, "{h} {s}: {v} {want}");
        let (body, top) = bowed(h, s);
        let name = format!("{h} {s}");
        plate_makes(
            &name,
            &body,
            (top, &equal(1.5)),
            [15.0, 0.0, 2.0],
            (want, 2e-4),
        );
    }
}

/// A chamfer asked by the width of its face, on the arc and on a straight edge: neither was looked at.
#[test]
fn a_chamfer_by_its_width_beside_a_round() {
    let c = 1.5;
    let size = Size::ChordWidth(mm(c * 2.0_f64.sqrt()));
    let (body, top) = bowed(3.5, 4.0);
    let want = bowed_by_sections(3.5, 4.0, c);
    plate_makes("arc", &body, (top, &size), [15.0, 0.0, 2.0], (want, 2e-4));
    let outline = [[0.0, 0.0], [30.0, 0.0], [30.0, 4.0], [0.0, 4.4]];
    let want = by_sections(&outline, (0, c), (2, 3.0));
    let sides = outline.iter().zip(outline.iter().cycle().skip(1));
    let body = extrude_xy(sides.map(|(&a, &b)| line(a, b)).collect(), vec![], 0.0, 2.0);
    plate_makes(
        "straight",
        &body,
        ([15.0, 0.0, 2.0], &size),
        [15.0, 4.2, 2.0],
        (want, 2e-6),
    );
}

/// A ring 2 thick, its outer rim chamfered and its hole's rounded: the flat between them is 4 wide, where
/// the two need 4.33. The body was 0.887843 short.
#[test]
fn a_ring_too_narrow_for_both() {
    let circle = |r: f64| vec![Segment::circle(p2(0.0, 0.0), r, Sense::Forward)];
    let body = extrude_xy(circle(12.0), vec![circle(8.0)], 0.0, 2.0);
    let want = core::f64::consts::PI
        * added_up(1.5, |z| {
            let (out, hole) = (12.0 - (z - 0.5).max(0.0), 8.0 + round_at(z));
            (out * out - hole * hole).max(0.0)
        });
    let asks = [
        BlendAsk {
            edges: vec![edge_at(&body, [0.0, 12.0, 2.0])],
            size: equal(1.5),
            section: Section::Chord,
        },
        BlendAsk {
            edges: vec![edge_at(&body, [0.0, 8.0, 2.0])],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        },
    ];
    for asks in [asks.to_vec(), asks.iter().rev().cloned().collect()] {
        let out = with_cx(|cx| blend_with(&body, &asks, &BlendOptions::default(), cx));
        let v = vol(&out.unwrap().done.body);
        assert!((v - want).abs() < 2e-6, "{v}, by hand {want}");
    }
}

/// Half a disc of radius 10, 2 thick, on sides that lean in by `lean` down to `y = -h`.
fn domed(lean: f64, h: f64) -> Brep {
    let sides = vec![
        arc([0.0, 0.0], 10.0, 0.0, core::f64::consts::PI),
        line([-10.0, 0.0], [lean - 10.0, -h]),
        line([lean - 10.0, -h], [10.0 - lean, -h]),
        line([10.0 - lean, -h], [10.0, 0.0]),
    ];
    extrude_xy(sides, vec![], 0.0, 2.0)
}

/// The volume of [`domed`] with the arc's upper edge chamfered 1.5 and the one at `y = -h` rounded by `r`,
/// which ends on the wall's lower edge, by level sections. The chamfer goes on past the arc's ends and
/// stops square where a side is nearest to the centre.
fn domed_by_sections(lean: f64, h: f64, r: f64) -> f64 {
    let k = lean / h;
    let wide = (4.0 * r - 4.0).sqrt();
    added_up(1.5, |z| {
        let q = 10.0 - (z - 0.5).max(0.0);
        let up = z - 2.0 + r;
        let s = h - (wide - (r * r - up * up).max(0.0).sqrt());
        let n = 400;
        let half = (0..n).map(|i| {
            let y = s * (f64::from(i) + 0.5) / f64::from(n);
            let cone = (q * q - y * y).max(0.0).sqrt();
            (10.0 - k * y).min(cone.max(y / k))
        });
        core::f64::consts::FRAC_PI_2 * q * q + 2.0 * half.sum::<f64>() * s / f64::from(n)
    })
}

/// Beside a side that goes into the circle carried on and out of it again, the round's edge lies under the
/// chamfer's foot carried on, only past the arc's end: the pick is carried. With the wide rounds the bodies
/// were 0.221274 and 0.194366 short, clean and without a word; those of 3 stay clear of where the chamfer
/// stops, which is not proved beforehand. The spline copies, where the chamfer alone is refused, are right
/// or refused.
#[test]
fn a_round_under_the_foot_past_the_arcs_end_only() {
    for (lean, h, r, want) in [
        (3.8, 8.0, 8.29, 490.092_154),
        (3.7, 7.8, 7.76, 486.597_605),
        (2.0, 8.0, 3.0, 539.676_881),
        (3.0, 9.0, 3.0, 560.413_947),
    ] {
        let by_hand = domed_by_sections(lean, h, r);
        assert!((by_hand - want).abs() < 5e-3, "{lean}: {by_hand}");
        let body = domed(lean, h);
        let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
        let twin = scx_bodyq::nurbs_twin_of(&body, &all).unwrap().body;
        for (body, copy) in [(&body, false), (&twin, true)] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for flip in [false, true] {
                    let mut asks = [
                        BlendAsk {
                            edges: vec![edge_at(body, [0.0, 10.0, 2.0])],
                            size: equal(1.5),
                            section: Section::Chord,
                        },
                        BlendAsk {
                            edges: vec![edge_at(body, [0.0, -h, 2.0])],
                            size: Size::Radius(mm(r)),
                            section: Section::Circle,
                        },
                    ];
                    if flip {
                        asks.reverse();
                    }
                    let why = format!("{lean} {copy} {proofs:?} {flip}");
                    let (doc, settings) =
                        (Document::default(), Settings::new().with_proofs(proofs));
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    match blend_with(body, &asks, &BlendOptions::default(), &mut cx) {
                        Ok(made) => {
                            let out = made.done.body;
                            let found =
                                scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
                            assert!(found.is_clean(), "{why}: {:?}", found.list);
                            let v = vol(&out);
                            assert!((v - want).abs() < 2e-4, "{why}: {v}, not {want}");
                        }
                        // named as a refusal or a case not built, no defect and no limit
                        Err(e) => assert!(
                            copy && matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                            "{why}: {e:?}"
                        ),
                    }
                }
            }
        }
    }
}

/// The chamfered edge is a spline, bent out and in; refused before.
#[test]
fn a_chamfer_on_a_spline_beside_a_round() {
    for (h, y) in [(3.5, 9.0), (6.0, 3.0)] {
        let top = Segment::Cubic {
            start: p2(30.0, h),
            c1: p2(20.0, y),
            c2: p2(10.0, y),
            end: p2(0.0, h),
        };
        let sides = vec![
            line([0.0, 0.0], [30.0, 0.0]),
            line([30.0, 0.0], [30.0, h]),
            top,
            line([0.0, h], [0.0, 0.0]),
        ];
        let body = extrude_xy(sides, vec![], 0.0, 2.0);
        let mid = [15.0, 0.25 * h + 0.75 * y, 2.0];
        as_each_alone(&body, (mid, 1.5), ([15.0, 0.0, 2.0], 3.0));
    }
}
