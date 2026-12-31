// Written for solidcorex. Apache-2.0.
//! Two edges opposite each other at a corner of four, blended in one request (row `PF11575`): the
//! upright of a box and the leaning edge of a loft on it whose top is turned, or two sides of the
//! outline where the loft stands on the box.
//!
//! The volumes of the first two edges are worked out apart from the kernel: the part is cut in
//! sections square to the leaning edge, each section's outline read from the box's planes and the
//! loft's bilinear walls, and the area outside either blend summed over the sections. A round's
//! outline there is the envelope of the balls whose centres are solved to touch both walls; a
//! chamfer's is the line between the points its size along each wall from the edge.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::atomic::{AtomicU64, Ordering};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerAt, CornerChoice, InsertError, Size, blend,
    blend_with,
};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_surface::blend::Section;

use crate::sc::{block, cut, edges_at, frame, mm, polygon, union, vertex_at, vol, with_cx};

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];
/// The middle of the box's upright under the corner `(10, 10, 0)`.
const UPRIGHT: [f64; 3] = [10.0, 10.0, -5.0];

/// A box 20 x 20 x 10 under `z = 0` and on it a loft 12 high to a square of 14 turned by `turn`
/// degrees; with the middle of the loft's edge from `(10, 10, 0)`.
fn part(turn: f64) -> (Brep, [f64; 3]) {
    let (s, c) = (sin(turn.to_radians()), cos(turn.to_radians()));
    let base = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
    let top = base.map(|[x, y]: [f64; 2]| [0.7 * (x * c - y * s), 0.7 * (x * s + y * c)]);
    let sections = [
        LoftSection::new(frame([0.0; 3], UP, X), polygon(&base)),
        LoftSection::new(frame([0.0, 0.0, 12.0], UP, X), polygon(&top)),
    ];
    let above = with_cx(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    });
    let body = union(&block([-10.0, -10.0, -10.0], [20.0, 20.0, 10.0]), &above);
    let middle = [0.5 * (10.0 + top[2][0]), 0.5 * (10.0 + top[2][1]), 6.0];
    (body, middle)
}

fn sampled<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The edges at `picks`, each with its own size, in one request.
fn at_once(b: &Brep, picks: &[([f64; 3], Size)]) -> Result<Brep, InsertError> {
    sampled(|cx| blend(b, &asked(b, picks), cx).map(|d| d.done.body))
}

fn asked(b: &Brep, picks: &[([f64; 3], Size)]) -> Vec<BlendAsk> {
    picks
        .iter()
        .map(|(at, size)| BlendAsk {
            edges: edges_at(b, &[*at]),
            size: size.clone(),
            section: match size {
                Size::Chamfer(_) => Section::Chord,
                _ => Section::Circle,
            },
        })
        .collect()
}

fn round(r: f64) -> Size {
    Size::Radius(mm(r))
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// `b` is a clean solid of `faces` faces and volume `want` within `off`.
fn is(case: &str, b: &Brep, faces: usize, want: f64, off: f64) {
    let report = sampled(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    assert_eq!(b.faces().len(), faces, "{case}");
    let v = vol(b);
    assert!((v - want).abs() < off, "{case}: {v}, {want}");
}

/// Rounds of one radius and of two, either edge picked first: the part less both rounds, and the
/// body that two requests make.
#[test]
fn an_upright_and_the_twisted_edge_over_it_are_rounded_in_one_request() {
    let (b, over) = part(15.0);
    for (below, above, want) in [
        (1.0, 1.0, 7461.1152),
        (2.0, 2.0, 7447.1577),
        (0.5, 1.5, 7459.3969),
    ] {
        let picks = [(UPRIGHT, round(below)), (over, round(above))];
        let case = format!("{below} and {above}");
        let one = at_once(&b, &picks).unwrap();
        is(&case, &one, 12, want, 1e-3);
        let turned = at_once(&b, &[picks[1].clone(), picks[0].clone()]).unwrap();
        is(&format!("{case}, turned"), &turned, 12, want, 1e-3);
        let two = at_once(&at_once(&b, &picks[..1]).unwrap(), &picks[1..]).unwrap();
        assert!((vol(&one) - vol(&two)).abs() < 1e-4, "{case}");
    }
}

/// Chamfers: the one on the loft's walls keeps its size along the whole edge, so it is cut
/// before the upright's. The other way round it takes 0.047 too much at 1, 0.33 at 2.
#[test]
fn an_upright_and_the_twisted_edge_over_it_are_chamfered_in_one_request() {
    let (b, over) = part(15.0);
    for (d, want) in [(1.0, 7454.3227), (2.0, 7419.9096)] {
        for picks in [[UPRIGHT, over], [over, UPRIGHT]] {
            let one = at_once(&b, &picks.map(|p| (p, chamfer(d)))).unwrap();
            is(&format!("{d}, {picks:?}"), &one, 12, want, 1e-3);
        }
    }
}

/// Two radii where every wall is flat: the axes of the two rounds pass apart.
#[test]
fn an_upright_and_the_edge_over_it_are_rounded_by_two_radii() {
    let (b, over) = part(0.0);
    let one = at_once(&b, &[(UPRIGHT, round(0.5)), (over, round(1.5))]).unwrap();
    is("0.5 and 1.5", &one, 12, 7497.9493, 1e-3);
}

/// Two sides of the outline the loft stands on, both on curved walls: the rounds are built
/// one after the other, and chamfers, each of which would move the other's edge, are refused.
#[test]
fn two_sides_of_a_twisted_foot_are_rounded_and_not_chamfered() {
    let (b, _) = part(8.0);
    let sides = [[0.0, 10.0, 0.0], [10.0, 0.0, 0.0]];
    let one = at_once(&b, &sides.map(|p| (p, round(1.0)))).unwrap();
    let first = at_once(&b, &[(sides[1], round(1.0))]).unwrap();
    let two = at_once(&first, &[(sides[0], round(1.0))]).unwrap();
    is("foot", &one, 12, vol(&two), 1e-4);
    assert!(at_once(&b, &sides.map(|p| (p, chamfer(1.0)))).is_err());
}

/// `p` turned half round the part's axis.
fn across([x, y, z]: [f64; 3]) -> [f64; 3] {
    [-x, -y, z]
}

/// A pair at each of two corners across from each other, both of which want turns. The rolling
/// ball's corner is not built between two edges that share no wall: picked at either corner, the
/// request is refused as the pair there alone is, whatever the other corner needs and in whichever
/// order the edges are picked. Left to the blend, both are built.
#[test]
fn a_corner_style_is_kept_where_another_corner_needs_turns() {
    let (b, over) = part(15.0);
    let near = [UPRIGHT, over];
    let far = near.map(across);
    let corners = [[10.0, 10.0, 0.0], [-10.0, -10.0, 0.0]];
    let ball = |picks: &[[f64; 3]], at: [f64; 3]| {
        let opts = BlendOptions {
            corner_at: vec![CornerAt {
                vertex: vertex_at(&b, at),
                corner: CornerChoice::RollingBall,
            }],
            ..BlendOptions::default()
        };
        let picks: Vec<_> = picks.iter().map(|&p| (p, round(1.0))).collect();
        sampled(|cx| blend_with(&b, &asked(&b, &picks), &opts, cx).map(|d| d.done.body))
    };
    let both = [near[0], near[1], far[0], far[1]];
    let mut turned = both;
    turned.reverse();
    let auto = both.map(|p| (p, round(1.0)));
    let one = at_once(&b, &auto).unwrap();
    let left = vol(&b) - 2.0 * (vol(&b) - 7461.1152);
    is("both corners", &one, 14, left, 2e-3);
    for (pair, at) in [near, far].into_iter().zip(corners) {
        let alone = ball(&pair, at).unwrap_err();
        assert_eq!(alone.kind(), ErrorKind::Unsupported, "{alone:?}");
        for picks in [&both, &turned] {
            let got = ball(picks, at).map(|b| vol(&b));
            assert_eq!(got.unwrap_err().name(), alone.name(), "{at:?}");
        }
    }
}

/// The steps a blend in turns began, and a stop set as the one at a place begins.
struct Steps<'a> {
    began: AtomicU64,
    stop: Option<(u64, &'a Stop)>,
}

impl Trace for Steps<'_> {
    fn event(&self, event: Event) {
        if let Event::Progress { .. } = event {
            let at = self.began.fetch_add(1, Ordering::Relaxed);
            if let Some((_, stop)) = self.stop.filter(|(when, _)| *when == at) {
                stop.set();
            }
        }
    }
}

/// `asks` on `grant` units, stopped as the step `halt` begins: the answer, the steps begun and the
/// work charged.
fn granted(
    b: &Brep,
    asks: &[BlendAsk],
    grant: u64,
    halt: Option<u64>,
) -> (Result<Blended, InsertError>, u64, u64) {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_budget(grant);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let steps = Steps {
        began: AtomicU64::new(0),
        stop: halt.map(|at| (at, &stop)),
    };
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &steps);
    let got = blend(b, asks, &mut cx);
    (got, steps.began.into_inner(), scratch.charged())
}

/// The corner of five edges: the untwisted part with the corner cut by a plane through it.
fn five() -> Brep {
    let (b, _) = part(0.0);
    let (s, h): (f64, f64) = (0.766_044_443_118_978, 1.1);
    let l = (2.0 * s * s + h * h).sqrt();
    let n = [s / l, s / l, h / l];
    let d = core::f64::consts::FRAC_1_SQRT_2;
    let x = [d, -d, 0.0];
    let y = [-n[2] * x[1], n[2] * x[0], n[0] * x[1] - n[1] * x[0]];
    let at: [f64; 3] = [10.0, 10.0, 0.0];
    let corner = [0, 1, 2].map(|i| at[i] - 20.0 * (x[i] + y[i]));
    let size = [mm(40.0), mm(40.0), mm(30.0)];
    let tool = with_cx(|cx| {
        scx_make::block(&frame(corner, n, x), size, cx)
            .unwrap()
            .body
    });
    cut(&b, &tool)
}

/// One allowance for the reading, every turn and the finish: no blend is built on more than its grant,
/// and one that runs out in the second turn, of the first order or of the one tried after it, is
/// answered as spent; a stop there ends the blend.
#[test]
fn turns_are_built_on_one_allowance_and_stopped_in_either_order() {
    let (b, over) = part(15.0);
    let pair = |s: Size| asked(&b, &[(UPRIGHT, s.clone()), (over, s)]);
    // the first order of the last refuses, so the other one's two turns come after it
    let cornered = five();
    let edge = [9.0, 5.256_207_926_045_877, 4.0];
    let again = asked(
        &cornered,
        &[([0.0, 10.0, 0.0], round(1.0)), (edge, round(1.0))],
    );
    let cases = [
        ("round 1", &b, pair(round(1.0)), 2),
        ("round 2", &b, pair(round(2.0)), 2),
        ("chamfer 1", &b, pair(chamfer(1.0)), 2),
        ("five", &cornered, again, 4),
    ];
    for (case, b, asks, steps) in cases {
        let (made, began, all) = granted(b, &asks, u64::MAX, None);
        let made = made.unwrap();
        assert_eq!(began, steps, "{case}");
        assert_eq!(made.done.report.work, all, "{case}");
        // the grants that end in each step: a march takes a share of what is left, so near the whole
        // work one grant may build where a larger one is spent, but none builds past itself
        let mut ended = vec![0; 5];
        for k in 0..31 {
            let grant = if k == 30 {
                all - 1
            } else {
                all * (30 - k) / 24
            };
            let (got, began, used) = granted(b, &asks, grant, None);
            match got {
                Ok(m) => {
                    assert!(used <= grant && began == steps, "{case}: {used} of {grant}");
                    assert_eq!(m.done.report.work, used, "{case}: {grant}");
                    let off = vol(&m.done.body) - vol(&made.done.body);
                    assert!(off.abs() < 1e-4, "{case}: {grant}, {off}");
                }
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{case}: {grant} of {all}");
                    assert!(k > 0, "{case}: {grant} of {all}");
                    ended[usize::try_from(began).unwrap()] += 1;
                }
            }
        }
        assert!(
            (1..=steps / 2).all(|k| ended[usize::try_from(2 * k).unwrap()] > 0),
            "{case}: {ended:?}"
        );
        for halt in 0..steps {
            let (got, began, _) = granted(b, &asks, u64::MAX, Some(halt));
            let got = got.map(|m| m.done.report.work);
            assert_eq!(
                got.unwrap_err().kind(),
                ErrorKind::Cancelled,
                "{case}: {halt}"
            );
            assert_eq!(began, halt + 1, "{case}");
        }
    }
}

/// The first round's face is trimmed again by the second's: each face made is there, on the edge it
/// rounds and of the ask that asked it, and an order given up leaves nothing said.
#[test]
fn each_face_made_names_its_pick_in_either_order_of_picks() {
    let (b, over) = part(15.0);
    let cornered = five();
    let edge = [9.0, 5.256_207_926_045_877, 4.0];
    for (b, picks) in [(&b, [UPRIGHT, over]), (&cornered, [[0.0, 10.0, 0.0], edge])] {
        for picks in [picks, [picks[1], picks[0]]] {
            let asks = asked(b, &picks.map(|p| (p, round(1.0))));
            let (made, ..) = granted(b, &asks, u64::MAX, None);
            let made = made.unwrap();
            assert!(made.made.len() >= 2);
            for m in &made.made {
                assert!(made.done.body.face(m.face()).is_some(), "{picks:?}: {m:?}");
                assert!(asks[m.ask()].edges.contains(&m.edge()), "{picks:?}: {m:?}");
            }
            assert!(
                (0..2).all(|k| made.made.iter().any(|m| m.ask() == k)),
                "{picks:?}"
            );
        }
    }
    let volume = at_once(
        &cornered,
        &[([0.0, 10.0, 0.0], round(1.0)), (edge, round(1.0))],
    );
    is("five", &volume.unwrap(), 14, 7251.1684, 1e-3);
}
