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
    BlendAsk, BlendOptions, Blended, Chamfer, CornerAt, CornerChoice, EdgeOverflow, InsertError,
    Overflow, Size, blend, blend_with,
};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::{atan, cos, hypot, sin, tan};
use scx_surface::blend::Section;

use crate::plan::as_nurbs;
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
    in_mode(Proofs::Sample, f)
}

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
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
/// and one that runs out in the second turn is answered as spent; a stop there ends the blend.
#[test]
fn turns_are_built_on_one_allowance_and_stopped_in_each() {
    let (b, over) = part(15.0);
    let pair = |s: Size| asked(&b, &[(UPRIGHT, s.clone()), (over, s)]);
    let bar = KINK.part();
    let mixed = |s: Size| asked(&bar, &[(KINK.inside(), s.clone()), (KINK.outside(), s)]);
    let cases = [
        ("round 1", &b, pair(round(1.0)), 2),
        ("round 2", &b, pair(round(2.0)), 2),
        ("chamfer 1", &b, pair(chamfer(1.0)), 2),
        ("inside and outside", &bar, mixed(round(3.0)), 2),
        ("inside and outside, chamfers", &bar, mixed(chamfer(3.0)), 2),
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
    let bar = KINK.part();
    for (b, picks) in [
        (&b, [UPRIGHT, over]),
        (&cornered, [[0.0, 10.0, 0.0], edge]),
        (&bar, [KINK.inside(), KINK.outside()]),
    ] {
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
    // each round runs on past the corner's five edges and is cut at each face there (row PF13001):
    // over its section, what stands inside all the body's planes adds up to 0.012313 and 0.535267 of
    // 7251.712376, and 0.000067 of that both take. A flat cap at the corner left 0.0035 on
    is("five", &volume.unwrap(), 13, 7_251.164_862, 2e-6);
}

/// A bar along x, `width` by `height`, that kinks at `at`: from there to `end` its bottom z = 0 rises,
/// its side y = 0 widens and its side y = `width` widens by the given slopes (below 0: it narrows).
/// Both sides lean by `lean` along y for 1 up. All walls are flat.
#[derive(Clone, Copy)]
struct Bar {
    width: f64,
    height: f64,
    at: f64,
    end: f64,
    rise: f64,
    near: f64,
    far: f64,
    lean: f64,
}

/// The block 40 x 40 x 60 with an arm of flat walls on its side x = 40 (issue 2983).
const ARM: Bar = Bar {
    width: 40.0,
    height: 60.0,
    at: 40.0,
    end: 64.0,
    rise: 0.5,
    near: 14.0 / 24.0,
    far: 0.0,
    lean: 0.0,
};
/// A bar whose bottom rises by 25 degrees and whose side widens by 30.
const KINK: Bar = Bar {
    width: 20.0,
    height: 34.0,
    at: 20.0,
    end: 35.0,
    rise: 0.466_307_658_154_998_6,
    near: 0.577_350_269_189_625_8,
    far: 0.0,
    lean: 0.0,
};

/// What a blend leaves beside two lines that meet at a slope, at a distance from where they meet.
type Off = fn(f64, f64, f64) -> f64;

/// A ball of radius `r` on the lines: it touches the first `t` before they meet and the second `t`
/// past it.
fn ball(slope: f64, r: f64, s: f64) -> f64 {
    let angle = atan(slope);
    let t = r * tan(0.5 * angle);
    if s <= -t || s >= t * cos(angle) {
        return 0.0;
    }
    r - (r * r - (s + t) * (s + t)).sqrt() - (s * slope).max(0.0)
}

/// A chamfer whose edges lie `d` along each line.
fn bevel(slope: f64, d: f64, s: f64) -> f64 {
    let angle = atan(slope);
    if s <= -d || s >= d * cos(angle) {
        return 0.0;
    }
    sin(angle) * (s + d) / (1.0 + cos(angle)) - (s * slope).max(0.0)
}

impl Bar {
    fn part(&self) -> Brep {
        let section = |x: f64| {
            let s = (x - self.at).max(0.0);
            let (n, f, u) = (-s * self.near, self.width + s * self.far, s * self.rise);
            let on = |y: f64, z: f64| [y + self.lean * z, z];
            let h = self.height;
            LoftSection::new(
                frame([x, 0.0, 0.0], X, [0.0, 1.0, 0.0]),
                polygon(&[on(n, u), on(f, u), on(f, h), on(n, h)]),
            )
        };
        let piece = |a: f64, b: f64| {
            let sections = [section(a), section(b)];
            with_cx(|cx| {
                loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
                    .unwrap()
                    .body
            })
        };
        union(&piece(0.0, self.at), &piece(self.at, self.end))
    }

    /// The middle of the inside edge, up the side y = 0 at the kink.
    fn inside(&self) -> [f64; 3] {
        let z = 0.5 * self.height;
        [self.at, self.lean * z, z]
    }

    /// The middle of the outside edge, across the bottom at the kink.
    fn outside(&self) -> [f64; 3] {
        [self.at, 0.5 * self.width, 0.0]
    }

    /// The middle of the edge up the side y = `width` at the kink.
    fn beyond(&self) -> [f64; 3] {
        let [x, y, z] = self.inside();
        [x, y + self.width, z]
    }

    /// The volume with the edges up the sides blended by `up` and the bottom's by `under`: an
    /// integral over x alone. Each side's blend fills (or, of a side that narrows, takes) its
    /// width beside the side over the height above the blended bottom; the bottom's takes its
    /// height over the bar's own width. On a side that leans the same holds of its section square
    /// to the edge, which is narrower across by the lean.
    fn blended(&self, off: Off, up: f64, under: f64) -> f64 {
        let long = self.end - self.at;
        let (w, h) = (self.width, self.height);
        let widen = self.near + self.far;
        let sharp =
            w * h * self.at + w * h * long + 0.5 * long * long * (widen * h - self.rise * w)
                - widen * self.rise * long * long * long / 3.0;
        let k = hypot(1.0, self.lean);
        let n = 200_000;
        let reach = 2.0 * up.max(under);
        let step = 2.0 * reach / f64::from(n);
        let side = |slope: f64, s: f64| slope.signum() * k * off(slope.abs() / k, up, s);
        let more: f64 = (0..n)
            .map(|i| {
                let s = -reach + (f64::from(i) + 0.5) * step;
                let cut = off(self.rise, under, s);
                let mut fill = side(self.near, s);
                if self.far != 0.0 {
                    fill += side(self.far, s);
                }
                let bottom = (s * self.rise).max(0.0) + cut;
                fill * (h - bottom) - cut * (w + s.max(0.0) * widen)
            })
            .sum();
        sharp + more * step
    }
}

/// The edges at `picks`, all of `b`'s, in one request.
fn in_one(b: &Brep, picks: &[([f64; 3], Size)], proofs: Proofs) -> Result<Brep, InsertError> {
    in_mode(proofs, |cx| {
        blend(b, &asked(b, picks), cx).map(|d| d.done.body)
    })
}

/// Every wall of `b` written as a spline net.
fn nets(b: &Brep) -> Brep {
    let faces: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    faces.into_iter().fold(b.clone(), |b, f| as_nurbs(&b, f))
}

/// Row `PF12079`, issue 2983: the block's upright beside the arm, an inside edge, and the bottom
/// edge under it, an outside one, rounded in one request: the volume worked out without the
/// kernel, and the body two requests make in either order.
#[test]
fn an_inside_and_an_outside_edge_opposite_at_a_corner_are_rounded_in_one_request() {
    let b = ARM.part();
    for (r, stated) in [(3.0, 156_577.873_7), (5.0, 156_581.192_1)] {
        let want = ARM.blended(ball, r, r);
        assert!((want - stated).abs() < 1e-4, "{r}: {want}");
        let picks = [(ARM.inside(), round(r)), (ARM.outside(), round(r))];
        let turned = [picks[1].clone(), picks[0].clone()];
        for (k, picks) in [&picks, &turned].into_iter().enumerate() {
            let case = format!("{r}, order {k}");
            is(&case, &at_once(&b, picks).unwrap(), 10, want, 1e-5);
            let two = at_once(&at_once(&b, &picks[..1]).unwrap(), &picks[1..]).unwrap();
            is(&format!("{case}, in two"), &two, 10, want, 1e-5);
        }
    }
}

/// Bars that kink: two radii, sides that lean, and the edge up the far side too, an inside one
/// and an outside one, so that the bottom's edge is opposite another at each end. On planes and
/// on spline copies of them, under both kinds of proof.
#[test]
fn the_edges_at_a_kink_are_rounded_in_one_request() {
    let bars = [
        ("plain", KINK),
        ("leaning in", Bar { lean: 0.18, ..KINK }),
        (
            "leaning out",
            Bar {
                lean: -0.18,
                ..KINK
            },
        ),
        ("widening", Bar { far: 0.36, ..KINK }),
        ("narrowing", Bar { far: -0.45, ..KINK }),
    ];
    for (name, bar) in bars {
        let b = bar.part();
        let copy = nets(&b);
        for (up, under) in [(0.3, 0.3), (3.0, 3.0), (4.0, 1.5), (1.0, 5.0)] {
            let mut picks = vec![(bar.inside(), round(up)), (bar.outside(), round(under))];
            if bar.far != 0.0 {
                picks.push((bar.beyond(), round(up)));
            }
            let want = bar.blended(ball, up, under);
            for _ in 0..2 {
                picks.reverse();
                for (walls, b) in [("planes", &b), ("nets", &copy)] {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let case = format!("{name}, {up} and {under}, {walls}, {proofs:?}");
                        let made =
                            in_one(b, &picks, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        is(&case, &made, b.faces().len() + picks.len(), want, 1e-5);
                    }
                }
            }
        }
    }
}

/// Two chamfers there: the outside one is cut first. The other way round a sliver of 0.0008 is left
/// at the corner at a size of 8, a face more.
#[test]
fn the_edges_at_a_kink_are_chamfered_in_one_request() {
    let b = KINK.part();
    let copy = nets(&b);
    for d in [1.0, 8.0] {
        let want = KINK.blended(bevel, d, d);
        let mut picks = vec![(KINK.inside(), chamfer(d)), (KINK.outside(), chamfer(d))];
        for _ in 0..2 {
            picks.reverse();
            for (walls, b) in [("planes", &b), ("nets", &copy)] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let case = format!("{d}, {walls}, {proofs:?}");
                    let made =
                        in_one(b, &picks, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    is(&case, &made, 10, want, 1e-5);
                }
            }
        }
    }
}

/// A corner style asked for at the corner is not dropped for two turns: there the request is refused.
#[test]
fn a_corner_style_at_a_kink_is_not_dropped() {
    let b = KINK.part();
    let asks = asked(
        &b,
        &[(KINK.inside(), round(2.0)), (KINK.outside(), round(2.0))],
    );
    let opts = BlendOptions {
        corner_at: vec![CornerAt {
            vertex: vertex_at(&b, [KINK.at, 0.0, 0.0]),
            corner: CornerChoice::RollingBall,
        }],
        ..BlendOptions::default()
    };
    let got = sampled(|cx| blend_with(&b, &asks, &opts, cx));
    let kind = got.map(|m| vol(&m.done.body)).unwrap_err().kind();
    assert!(
        matches!(kind, ErrorKind::Unsupported | ErrorKind::Refused),
        "{kind:?}"
    );
}

/// Twisted walls beside the kink: the block's side stands upright where its loft's leans, or the
/// loft's bottom turns along its length. On some of them one order of the two rounds is refused and
/// the other is built. The volumes are summed without the kernel from the envelopes of the balls
/// whose centres are solved to touch both walls.
#[test]
fn the_edges_at_a_kink_beside_twisted_walls_are_rounded_in_one_request() {
    // how far the sides lean over their height, how far the bottom turns, and the volume at 1 and 4
    for (lean, turn, faces, want) in [
        (-6.0, 0.0, 11, [24_656.395_5, 24_657.859_4]),
        (6.0, 0.0, 11, [24_656.469_4, 24_659.051_4]),
        (0.0, 2.0, 10, [24_463.103_1, 24_464.692_6]),
        (-6.0, 2.0, 11, [24_508.063_4, 24_509.053_1]),
    ] {
        let section = |x: f64| {
            let s = (x - KINK.at).max(0.0);
            let (n, u) = (-s * KINK.near, s * KINK.rise);
            let far = if s > 0.0 { u + turn } else { u };
            let outline = [[n, u], [20.0, far], [20.0 + lean, 34.0], [n + lean, 34.0]];
            LoftSection::new(frame([x, 0.0, 0.0], X, [0.0, 1.0, 0.0]), polygon(&outline))
        };
        let piece = |a: f64, b: f64| {
            let sections = [section(a), section(b)];
            with_cx(|cx| {
                loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
                    .unwrap()
                    .body
            })
        };
        let b = union(&piece(0.0, KINK.at), &piece(KINK.at, KINK.end));
        for (r, want) in [1.0, 4.0].into_iter().zip(want) {
            let mut picks = vec![
                ([KINK.at, 0.5 * lean, 17.0], round(r)),
                (KINK.outside(), round(r)),
            ];
            for _ in 0..2 {
                picks.reverse();
                let case = format!("lean {lean}, turn {turn}, {r}");
                is(&case, &at_once(&b, &picks).unwrap(), faces, want, 2e-4);
            }
        }
    }
}

/// The outside chamfer's plane runs past the bar's end from 15 / cos 25 = 16.5507 on, where its edge
/// there has no room on the end face: refused on the picked edge, on planes with a size that fits.
/// No other route answers then: one left 72 too much at 17. An inside one longer than its side is
/// refused too.
#[test]
fn two_chamfers_at_a_kink_are_refused_where_the_outside_one_is() {
    let b = KINK.part();
    let copy = nets(&b);
    let mut missed = Vec::new();
    for (walls, b) in [("planes", &b), ("nets", &copy)] {
        let pair = |up: f64, under: f64| {
            vec![
                (KINK.inside(), chamfer(up)),
                (KINK.outside(), chamfer(under)),
            ]
        };
        let outside = edges_at(b, &[KINK.outside()])[0];
        for order in 0..2 {
            let turned = |mut picks: Vec<([f64; 3], Size)>| {
                if order == 1 {
                    picks.reverse();
                }
                picks
            };
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let case = format!("{walls}, order {order}, {proofs:?}");
                for (under, want) in [(16.54, 23_428.432_193), (16.55, 23_426.889_299)] {
                    let case = format!("{case}, 1 and {under}");
                    let made = in_one(b, &turned(pair(1.0, under)), proofs)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    is(&case, &made, 10, want, 1e-5);
                }
                for (up, under) in [(1.0, 16.56), (1.0, 17.0), (1.0, 34.0), (21.0, 1.0)] {
                    for over in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                        let opts = BlendOptions {
                            edge_overflow: over,
                            ..BlendOptions::default()
                        };
                        let asks = asked(b, &turned(pair(up, under)));
                        let got = in_mode(proofs, |cx| blend_with(b, &asks, &opts, cx));
                        let got = got.map(|m| vol(&m.done.body));
                        // the limit is named on planes; on nets the edge alone, by another name
                        // under Prove, as an inside one too long is
                        let right = match &got {
                            Err(e) if up > under => {
                                matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
                            }
                            Err(InsertError::TooLarge { edge, fits, .. }) => {
                                *edge == outside && (fits - 16.540_668_784).abs() < 1e-5
                            }
                            Err(InsertError::NoRoom { edge, .. }) => {
                                walls == "nets" && *edge == outside
                            }
                            Err(InsertError::Unrolled { overflow, .. }) => {
                                walls == "nets"
                                    && matches!(&**overflow, Overflow::Off { edge, .. } if *edge == outside)
                            }
                            _ => false,
                        };
                        if !right {
                            missed.push(format!("{case}, {up} and {under}, {over:?}: {got:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
}
