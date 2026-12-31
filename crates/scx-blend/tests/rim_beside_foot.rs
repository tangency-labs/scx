// Written for solidcorex. Apache-2.0.
//! The rim of a recess rounded or chamfered beside the round at a wall's foot (row `PF12542`, issue
//! #3227).
//!
//! **The part.** A plate 70 x 50 x 10 with a wall 10 thick on it, `x` 0 to 10, up to `z` = 30, its foot
//! rounded by `R`. In the plate's top a recess 25 x 20 x 4, its near side `gap` past the end of that
//! round. The rim's four edges are blended in one call.
//!
//! **What fits.** The blend of the near edge takes `r` of the flat strip beside it, so it fits where
//! `r <= gap`. The two edges square to it end at the recess's corners, on that strip too: their contact
//! lines carried on would leave the plate's top over the foot's round, but the corner ends them first.
//!
//! **Truth.** The blend's section times the rim's length, and at each corner the section turned about the
//! corner's upright by a quarter (a round), or carried on to the corner's mitre (a chamfer). The place
//! of the recess is not in it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, RollWhy, Size, TurnChoice, blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The outline `segs` swept from `z0` to `z1`.
fn swept(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let span = Span::new(Length::from_mm(z0), Length::from_mm(z1));
    with_cx(Proofs::Prove, |cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let made = scx_make::extrude(&region, &Frame::WORLD, span, cx);
        made.unwrap().body
    })
}

/// A box from `lo` to `hi`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let p = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    let p = p.map(|[x, y]| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    swept(segs, lo[2], hi[2])
}

fn combined(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, how, cx).unwrap().body)
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let off = |shape: &EdgeShape| match shape {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - p).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let mut edges: Vec<_> = b.edges().collect();
    edges.sort_by(|a, b| off(a.shape()).total_cmp(&off(b.shape())));
    edges[0].id()
}

fn blended(proofs: Proofs, b: &Brep, edges: &[EdgeId], size: Size) -> Result<Brep, InsertError> {
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let edges = edges.to_vec();
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx)).map(|m| m.done.body)
}

fn radius(r: f64) -> Size {
    Size::Radius(Length::from_mm(r))
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(Length::from_mm(d)))
}

/// The plate and its wall, the foot rounded by `foot`.
fn walled(foot: f64) -> Brep {
    let plate = block([0.0, 0.0, 0.0], [70.0, 50.0, 10.0]);
    let wall = block([0.0, 0.0, 10.0], [10.0, 50.0, 30.0]);
    let b = combined(&plate, &wall, BooleanOp::Union);
    let edge = edge_at(&b, [10.0, 25.0, 10.0]);
    blended(Proofs::Prove, &b, &[edge], radius(foot)).unwrap()
}

/// The part, the recess turned by `turn` degrees about its corner nearest the wall, and the rim's edges.
fn turned(foot: f64, gap: f64, turn: f64) -> (Brep, [EdgeId; 4]) {
    turned_at(foot, gap, turn, 25.0)
}

/// [`turned`], that corner at `y`.
fn turned_at(foot: f64, gap: f64, turn: f64, y: f64) -> (Brep, [EdgeId; 4]) {
    let (s, c) = turn.to_radians().sin_cos();
    let at = |u: f64, v: f64| Point2::new(10.0 + foot + gap + u * c - v * s, y + u * s + v * c);
    let away = |v: f64| if turn > 0.0 { v - 20.0 } else { v };
    let p = [[0.0, 0.0], [25.0, 0.0], [25.0, 20.0], [0.0, 20.0]].map(|[u, v]| at(u, away(v)));
    let segs = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    let b = combined(&walled(foot), &swept(segs, 6.0, 11.0), BooleanOp::Subtract);
    let mids = [0, 1, 2, 3].map(|i| p[i] + (p[(i + 1) % 4] - p[i]) * 0.5);
    let rim = mids.map(|m| edge_at(&b, [m.x, m.y, 10.0]));
    (b, rim)
}

/// The part, and the rim's edges: the near one, the far one and the two between them.
fn part(foot: f64, gap: f64) -> (Brep, [EdgeId; 4]) {
    let near = 10.0 + foot + gap;
    let recess = block([near, 15.0, 6.0], [near + 25.0, 35.0, 11.0]);
    let b = combined(&walled(foot), &recess, BooleanOp::Subtract);
    let mid = near + 12.5;
    let at = [[near, 25.0], [near + 25.0, 25.0], [mid, 15.0], [mid, 35.0]];
    let rim = at.map(|[x, y]| edge_at(&b, [x, y, 10.0]));
    (b, rim)
}

/// The part's volume with nothing blended but the foot.
fn plain(foot: f64) -> f64 {
    70.0 * 50.0 * 10.0 + 10.0 * 50.0 * 20.0 + (1.0 - PI / 4.0) * foot * foot * 50.0 - 2000.0
}

/// What rounds of `r` on the four edges take: at a corner the integral of `x (r - sqrt(r^2 - (r - x)^2))`
/// for `x` from 0 to `r`, a quarter turn of it.
fn rounds(r: f64) -> f64 {
    let corner = (5.0 / 6.0 - PI / 4.0) * r * r * r;
    (1.0 - PI / 4.0) * r * r * 90.0 + 4.0 * 0.5 * PI * corner
}

/// What chamfers of `d` take: at a corner a pyramid on the square of side `d`.
fn chamfers(d: f64) -> f64 {
    45.0 * d * d + 4.0 * d * d * d / 3.0
}

fn volume_of(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = volume(b, rel, &mut scratch, &mut budget, &Stop::new());
    got.unwrap().value
}

/// One clean solid of the volume `truth`.
fn holds(b: &Brep, truth: f64, what: &str) {
    let found = with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
    let got = volume_of(b);
    let off = got - truth;
    assert!(off.abs() < 2e-6, "{what}: {got} for {truth}, {off:e} off");
}

fn rim_holds(foot: f64, gap: f64, size: f64, round: bool) {
    let (b, rim) = part(foot, gap);
    let (ask, taken) = if round {
        (radius(size), rounds(size))
    } else {
        (chamfer(size), chamfers(size))
    };
    for proofs in MODES {
        let what = format!("{proofs:?} foot {foot} gap {gap} size {size} round {round}");
        let made = blended(proofs, &b, &rim, ask.clone()).unwrap_or_else(|e| panic!("{what}: {e}"));
        holds(&made, plain(foot) - taken, &what);
    }
}

/// From a strip as wide as the round needs to one it had been refused on.
#[test]
fn a_rim_round_that_fits_the_strip_beside_a_rounded_foot_builds() {
    for (gap, r) in [
        (1.0, 0.4),
        (1.0, 0.8),
        (1.0, 1.0),
        (2.0, 0.8),
        (3.0, 0.8),
        (4.0, 1.0),
    ] {
        rim_holds(6.0, gap, r, true);
    }
}

#[test]
fn the_foots_own_size_changes_nothing() {
    for foot in [1.0, 3.0, 15.0] {
        rim_holds(foot, 1.0, 0.8, true);
    }
}

#[test]
fn a_rim_chamfer_that_fits_the_strip_builds() {
    for (gap, d) in [(1.0, 0.8), (1.0, 1.0), (2.0, 0.8)] {
        rim_holds(6.0, gap, d, false);
    }
}

/// The recess's corner, not a side, nearest the foot: the ball turns about the corner, so its round
/// needs its radius there and no more. A chamfer's mitre needs the reach of the mitre.
#[test]
fn a_turned_recess_needs_no_more_room_at_its_corner() {
    for (gap, turn) in [(0.801, -20.0), (0.8001, 45.0), (0.9, -45.0), (1.0, 20.0)] {
        let (b, rim) = turned(6.0, gap, turn);
        for proofs in MODES {
            let what = format!("{proofs:?} gap {gap} turn {turn}");
            let made =
                blended(proofs, &b, &rim, radius(0.8)).unwrap_or_else(|e| panic!("{what}: {e}"));
            holds(&made, plain(6.0) - rounds(0.8), &what);
        }
    }
    for proofs in MODES {
        let (b, rim) = turned(6.0, 1.2, 45.0);
        let made = blended(proofs, &b, &rim, chamfer(0.8)).unwrap();
        holds(&made, plain(6.0) - chamfers(0.8), "chamfer, turned");
        let (b, rim) = turned(6.0, 0.7, 45.0);
        assert!(blended(proofs, &b, &rim, radius(0.8)).is_err(), "no room");
    }
}

/// Wider than the strip, the near round has no flat face to end on, and no corner is made between it and
/// its neighbours: the refusal names the edge where the foot's round begins. The strip's own width builds
/// (above).
#[test]
fn a_rim_round_wider_than_the_strip_is_refused_by_the_foots_name() {
    for (gap, r) in [(1.0, 1.001), (1.0, 1.2), (0.5, 0.8)] {
        let (b, rim) = part(6.0, gap);
        let foot = edge_at(&b, [16.0, 25.0, 10.0]);
        for proofs in MODES {
            let what = format!("{proofs:?} gap {gap} r {r}");
            let e = blended(proofs, &b, &rim, radius(r)).expect_err(&what);
            let InsertError::Unrolled { why, .. } = &e else {
                panic!("{what}: {e:?}");
            };
            assert_eq!(*why, RollWhy::PastFoot { edge: foot }, "{what}");
            assert!(e.to_string().contains("rounded foot of the wall"), "{e}");
        }
    }
}

/// What mitred rounds of `r` on the four edges take: at a corner the integral of the squared setback.
fn mitred_rounds(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r * 90.0 + 4.0 * (5.0 / 3.0 - PI / 2.0) * r * r * r
}

/// Asked for mitred turns, no ball turns about the recess's corner: each rail runs on to where the two
/// cross, `r √2` from the corner. Beside a strip that holds that, the mitre is built. A narrower one,
/// though it holds the ball's turn, ends short of the mitre's tip: refused.
#[test]
fn a_mitred_turn_needs_the_reach_of_its_mitre() {
    let r = 0.8;
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    for (gap, fits) in [(1.2, true), (1.1, false), (0.9, false), (0.82, false)] {
        let (b, rim) = turned(6.0, gap, 45.0);
        let ask = BlendAsk {
            edges: rim.to_vec(),
            size: radius(r),
            section: Section::Circle,
        };
        for proofs in MODES {
            let what = format!("{proofs:?} gap {gap}");
            match with_cx(proofs, |cx| {
                blend_with(&b, std::slice::from_ref(&ask), &opts, cx)
            }) {
                Ok(made) => {
                    assert!(fits, "{what}: past the foot's edge");
                    holds(&made.done.body, plain(6.0) - mitred_rounds(r), &what);
                }
                Err(e) => assert!(!fits, "{what}: {e}"),
            }
        }
    }
}

/// `b` bored through from below by 0.15 about the upright at (`x`, `y`).
fn bored(b: &Brep, [x, y]: [f64; 2]) -> Brep {
    use scx_num::vector3d::Vec3;
    let at = Frame::new(Point3::new(x, y, -1.0), Vec3::Z, Vec3::X).unwrap();
    let (r, h) = (Length::from_mm(0.15), Length::from_mm(20.0));
    let bore = with_cx(Proofs::Prove, |cx| {
        scx_make::cylinder(&at, r, h, cx).unwrap().body
    });
    combined(b, &bore, BooleanOp::Subtract)
}

/// The edges of `to` that lie where `rim` lies on `from`.
fn same_rim(from: &Brep, rim: [EdgeId; 4], to: &Brep) -> [EdgeId; 4] {
    rim.map(|e| match from.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => {
            let p = curve.point(interval.mid());
            edge_at(to, [p.x, p.y, p.z])
        }
        EdgeShape::Collapsed => panic!("a rim edge"),
    })
}

/// The recess turned out over the plate's side, so that three corners are left, and a bore across the
/// contact line beside one of its sides: the ball's corners then give way to mitres, unasked. Beside a
/// strip that holds the ball's turn and not the mitre no mitre is built.
#[test]
fn a_mitre_in_the_balls_place_needs_its_own_reach() {
    let r = 0.8;
    for (gap, mitre_fits) in [(0.82, false), (0.9, false), (1.1, false), (1.2, true)] {
        let (b, rim) = turned_at(6.0, gap, -45.0, 15.0);
        let whole = blended(Proofs::Prove, &b, &rim, radius(r)).unwrap();
        // 10 along the side from the corner by the wall, 0.8 out
        let c = 0.5_f64.sqrt();
        let at = [16.0 + gap + 9.2 * c, 15.0 - 10.8 * c];
        let truth = volume_of(&bored(&whole, at));
        let b2 = bored(&b, at);
        let rim = same_rim(&b, rim, &b2);
        for proofs in MODES {
            let what = format!("{proofs:?} gap {gap}");
            let Ok(made) = blended(proofs, &b2, &rim, radius(r)) else {
                assert!(!mitre_fits, "{what}");
                continue;
            };
            let mitred = truth + 0.75 * (rounds(r) - mitred_rounds(r));
            let by_mitre = (volume_of(&made) - mitred).abs() < 1e-3;
            assert!(
                mitre_fits || !by_mitre,
                "{what}: mitred past the foot's edge"
            );
            holds(&made, if by_mitre { mitred } else { truth }, &what);
        }
    }
}

/// A small bore through the strip where a side's contact line runs, a little before the corner: that
/// rail leaves the top there first, however it goes on. The round is refused, or it is the one made
/// before the bore, its corners the ball's or, where that is not built, all mitred.
#[test]
fn a_rail_that_leaves_before_the_corner_is_judged_there() {
    let (b, rim) = part(6.0, 1.0);
    let ask = radius(0.8);
    let whole = blended(Proofs::Prove, &b, &rim, ask.clone()).unwrap();
    for x in [17.3, 17.6, 18.5] {
        let truth = volume_of(&bored(&whole, [x, 14.2]));
        let bored = bored(&b, [x, 14.2]);
        let rim = same_rim(&b, rim, &bored);
        for proofs in MODES {
            if let Ok(made) = blended(proofs, &bored, &rim, ask.clone()) {
                let mitred = truth + rounds(0.8) - mitred_rounds(0.8);
                let ball = (volume_of(&made) - truth).abs() < (volume_of(&made) - mitred).abs();
                let truth = if ball { truth } else { mitred };
                holds(&made, truth, &format!("{proofs:?} bore at {x}"));
            }
        }
    }
}

/// With less work granted than the blend needs, it says so, and never that it does not fit.
#[test]
fn a_short_grant_is_said_and_no_refusal() {
    let (b, rim) = part(6.0, 1.0);
    let ask = BlendAsk {
        edges: rim.to_vec(),
        size: radius(0.8),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut built = 0;
    for grant in (0..28).map(|k| 1_u64 << k) {
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match blend(&b, std::slice::from_ref(&ask), &mut cx) {
            Ok(made) => {
                built += 1;
                let what = format!("granted {grant}");
                holds(&made.done.body, plain(6.0) - rounds(0.8), &what);
            }
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e}"),
        }
    }
    assert!(built > 0);
}
