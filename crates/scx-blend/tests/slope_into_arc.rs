// Written for solidcorex. Apache-2.0.
//! A round along a slope and the narrow arc it runs into, or along the arc alone, where a corner cut off
//! at a slant leaves the end face narrower than the round at the arc's middle (issue #4084). The slope and
//! the arc meet in an edge that points into the part, 7.25 degrees off smooth.
//!
//! The volumes are integrals over slices square to the edge's plane, made apart from the kernel. At `x` the
//! round stands `d` inside each wall. Along the slope it takes a strip `d` wide, along the arc the part of
//! the ring `d` wide that lies under the slanted cut. At the edge between them the ball swings round the edge
//! and takes a sector of radius `d` ([`TurnChoice::Auto`]), or the two rounds are mitred and take what lies
//! between that sector and where their sides cross as well ([`TurnChoice::MitreFirst`]).

#![allow(clippy::unwrap_used, clippy::panic)]

use crate::sc::{arc, cut, edges_at, extrude_in, frame, line, mm, polygon, sound, vol, with_cx};
use core::f64::consts::{FRAC_PI_2, PI};
use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeShape, Face, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, atan2, cos, hypot, sin};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The slope rises 14 over 40.
const RISE: f64 = 0.35;
/// The arc's two ends, in y and z; it bulges out by 2 between them.
const ENDS: [[f64; 2]; 2] = [[10.0, 24.0], [15.0, 32.0]];
/// A point of the slope's edge, and y and z of one on the arc.
const ON_SLOPE: [f64; 3] = [20.0, -10.0, 17.0];

/// The arc's radius and its centre in y and z.
fn ring() -> (f64, [f64; 2]) {
    let l = hypot(5.0, 8.0);
    let r = (l * l / 4.0 + 4.0) / 4.0;
    let out = [8.0 / l, -5.0 / l];
    (r, [12.5 - out[0] * (r - 2.0), 28.0 - out[1] * (r - 2.0)])
}

fn on_arc() -> [f64; 3] {
    let l = hypot(5.0, 8.0);
    [20.0, 12.5 + 16.0 / l, 28.0 - 10.0 / l]
}

/// Turned about z by `turn`.
fn turned([x, y, z]: [f64; 3], turn: f64) -> [f64; 3] {
    let (c, s) = (cos(turn), sin(turn));
    [c * x - s * y, s * x + c * y, z]
}

/// The part, turned about z: the slope starts at a flat 10 wide, or at the wall where `flat` is not set.
fn part(flat: bool, turn: f64) -> Brep {
    part_cut_at(1.0, flat, turn)
}

/// [`part`] with the corner cut off at x = 20 `side`, at -20 its mirror image.
fn part_cut_at(side: f64, flat: bool, turn: f64) -> Brep {
    let (r, c) = ring();
    let [from, to] = ENDS.map(|[y, z]| atan2(z - c[1], y - c[0]));
    let low = if flat { 10.0 } else { 6.5 };
    let mut outline = if flat {
        vec![
            line([-40.0, 10.0], [-30.0, 10.0]),
            line([-30.0, 10.0], ENDS[0]),
        ]
    } else {
        vec![line([-40.0, low], ENDS[0])]
    };
    outline.extend([
        arc(c, r, from, to - from),
        line(ENDS[1], [15.0, 45.0]),
        line([15.0, 45.0], [-40.0, 45.0]),
        line([-40.0, 45.0], [-40.0, low]),
    ]);
    let at = |p| turned(p, turn);
    let f = frame(
        at([-20.0, 0.0, 0.0]),
        at([1.0, 0.0, 0.0]),
        at([0.0, 1.0, 0.0]),
    );
    let body = extrude_in(&f, outline, vec![], 0.0, 40.0);
    // past the plane x + z = 48, or its mirror image
    let g = frame(
        at([0.0, 60.0 * side, 0.0]),
        at([0.0, -side, 0.0]),
        at([side, 0.0, 0.0]),
    );
    let far = polygon(&[[20.0, 28.0], [30.0, 18.0], [30.0, 60.0], [-12.0, 60.0]]);
    cut(&body, &extrude_in(&g, far, vec![], 0.0, 120.0))
}

fn rounded(
    b: &Brep,
    picks: &[[f64; 3]],
    r: f64,
    turn: TurnChoice,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges_at(b, picks),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx).map(|d| d.done.body)
}

/// The integral of `f` from `a` to `b`, by the midpoint rule after `t -> sin t` with Richardson's step: the
/// rule's ends stand still, so a square root there does no harm.
fn integral(a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> f64 {
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    let by = |n: u32| {
        let w = PI / f64::from(n);
        (0..n)
            .map(|i| (f64::from(i) + 0.5) * w - FRAC_PI_2)
            .map(|t| f(m + h * sin(t)) * cos(t))
            .sum::<f64>()
            * w
            * h
    };
    (4.0 * by(400) - by(200)) / 3.0
}

/// The integral over the slices of a round of radius `r`: `f` of how far inside the walls it stands, and how
/// high the slanted cut leaves the part there.
fn over_slices(r: f64, f: &dyn Fn(f64, f64) -> f64) -> f64 {
    integral(0.0, r, &|x| {
        f(r - (r * r - (r - x) * (r - x)).sqrt(), 28.0 + x)
    })
}

/// The ring `d` wide inside the arc, from the arc's lower end up to the height `top`.
fn ring_under(d: f64, top: f64) -> f64 {
    let (big, c) = ring();
    let from = atan2(ENDS[0][0] - c[0], c[1] - ENDS[0][1]);
    integral(big - d, big, &|p| {
        p * (acos(((c[1] - top) / p).clamp(-1.0, 1.0)) - from)
    })
}

/// What the round takes along the arc.
fn along_arc(r: f64) -> f64 {
    over_slices(r, &ring_under)
}

/// What it takes along the slope.
fn along_slope(r: f64, flat: bool) -> f64 {
    let k = hypot(1.0, RISE);
    over_slices(r, &|d, _| {
        if flat {
            // it runs on over the flat's plane, to the wall at most
            let past = (d * k - 3.5).max(0.0);
            40.0 * k * d + 0.5 * d * d / RISE - 0.5 * past * past / RISE
        } else {
            50.0 * k * d - 0.5 * d * d * RISE
        }
    })
}

/// What it takes at the edge between them.
fn at_kink(r: f64, turn: TurnChoice) -> f64 {
    let (big, c) = ring();
    let k = hypot(1.0, RISE);
    // the slope's line from the arc's centre, and the angle between the two walls
    let off = (c[1] - 10.0 - (c[0] + 30.0) * RISE) / k;
    let bend = acos(off / big);
    over_slices(r, &|d, _| {
        let sector = 0.5 * d * d * bend;
        if turn == TurnChoice::Auto {
            return sector;
        }
        let small = big - d;
        let a = acos((off - d) / small);
        0.5 * d * (big * sin(bend) - small * sin(a)) + 0.5 * big * small * sin(a - bend)
            - 0.5 * small * small * (a - bend)
    })
}

/// Whether the two faces are the ring the ball swings out about the edge between the slope and the arc, and the
/// arc's round, and meet in the ball's section where the arc's round begins.
fn ring_and_round(b: &Brep, pair: [FaceId; 2], r: f64) -> bool {
    let [Some(one), Some(two)] = pair.map(|f| b.face(f)) else {
        return false;
    };
    let is = |x: f64, y: f64| (x - y).abs() < 1e-9;
    let is_ring = |f: Face<'_>| match f.surface() {
        Surface::Torus(t) => {
            let o = t.frame().origin();
            is(t.major().mm(), r)
                && is(t.minor().mm(), r)
                && is(o.y, ENDS[0][0])
                && is(o.z, ENDS[0][1])
        }
        _ => false,
    };
    let (swung, round) = if is_ring(one) { (one, two) } else { (two, one) };
    // the arc's round begins in the plane through the arc's axis and its lower end
    let (_, c) = ring();
    let out = [ENDS[0][0] - c[0], ENDS[0][1] - c[1]];
    let begins = |e: Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(s),
            ..
        } => {
            let (o, n) = (s.frame().origin(), Vec3::from(s.frame().z()));
            is(s.radius().mm(), r)
                && is(o.x, 20.0 - r)
                && is(n.x, 0.0)
                && is(n.y * out[0] + n.z * out[1], 0.0)
        }
        _ => false,
    };
    is_ring(swung)
        && matches!(round.surface(), Surface::Procedural(_))
        && swung
            .uses()
            .any(|u| begins(u.edge()) && u.edge().fins().any(|x| x.face == round.id()))
}

/// `r` along both edges takes the volume by hand, on the part with the flat and the one without.
#[track_caller]
fn both(r: f64, turn: TurnChoice, proofs: Proofs) {
    for flat in [true, false] {
        let b = part(flat, 0.0);
        let what = format!("{r} {turn:?} {proofs:?}, flat {flat}");
        let want = along_slope(r, flat) + along_arc(r) + at_kink(r, turn);
        let done = rounded(&b, &[ON_SLOPE, on_arc()], r, turn, proofs)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let took = vol(&b) - vol(&done);
        assert!((took - want).abs() < 2e-5, "{what}: {took} for {want}");
        if turn == TurnChoice::Auto && r == 3.5 {
            // the full check cannot settle where the swung ball's ring and the arc's round, one tangent to
            // the other all along their edge, part from each other
            let f = with_cx(|cx| scx_check::check(&done, cx, Scope::Full).unwrap());
            assert!(
                f.list.is_empty() && f.class == Class::Solid,
                "{what}: {f:?}"
            );
            for u in &f.undecided {
                let Undecided::SsiRefused { a, b, .. } = u else {
                    panic!("{what}: {u:?}");
                };
                assert!(ring_and_round(&done, [*a, *b], r), "{what}: {u:?}");
            }
        } else {
            sound(&what, &done);
        }
    }
}

/// The sizes on both sides of 3.40, where the ball's foot at the arc's middle leaves the end face.
const SIZES: [f64; 7] = [2.0, 3.0, 3.38, 3.42, 3.5, 3.9, 4.0];

#[test]
fn a_slope_and_a_narrow_arc_are_rounded_with_the_ball_swung_between_them() {
    for r in SIZES {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            both(r, TurnChoice::Auto, proofs);
        }
    }
}

#[test]
fn a_slope_and_a_narrow_arc_are_rounded_mitred() {
    for r in SIZES {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            both(r, TurnChoice::MitreFirst, proofs);
        }
    }
}

#[test]
fn a_narrow_arc_alone_is_rounded_to_the_slanted_cut() {
    let b = part(true, 0.0);
    for r in SIZES {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = rounded(&b, &[on_arc()], r, TurnChoice::Auto, proofs)
                .unwrap_or_else(|e| panic!("{r} {proofs:?}: {e:?}"));
            let (took, want) = (vol(&b) - vol(&done), along_arc(r));
            assert!(
                (took - want).abs() < 2e-5,
                "{r} {proofs:?}: {took} for {want}"
            );
            sound("the arc alone", &done);
        }
    }
}

/// A chamfer as wide on both faces, on the arc from a square wall: at `x` it stands `size - x` inside the
/// arc's wall.
#[test]
fn a_narrow_arc_from_a_square_wall_is_chamfered_to_the_slanted_cut() {
    let b = from_a_wall();
    for size in [2.0, 3.0, 3.38, 3.42, 3.5, 3.9] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: edges_at(&b, &[on_arc()]),
                size: Size::Chamfer(Chamfer::Equal(mm(size))),
                section: Section::Chord,
            };
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{size} {proofs:?}: {e:?}"))
                .done
                .body;
            let want = integral(0.0, size, &|x| ring_under(size - x, 28.0 + x));
            let took = vol(&b) - vol(&done);
            assert!(
                (took - want).abs() < 2e-5,
                "{size} {proofs:?}: {took} for {want}"
            );
            sound("the chamfered arc", &done);
        }
    }
}

/// The arc alone, starting at a wall square to it, with the corner cut off.
fn from_a_wall() -> Brep {
    let (r, c) = ring();
    let [from, to] = ENDS.map(|[y, z]| atan2(z - c[1], y - c[0]));
    // the wall lies in the plane through the arc's axis
    let back = [c[0] - 8.0 * cos(from), c[1] - 8.0 * sin(from)];
    let outline = vec![
        line(back, ENDS[0]),
        arc(c, r, from, to - from),
        line(ENDS[1], [15.0, 45.0]),
        line([15.0, 45.0], [back[0], 45.0]),
        line([back[0], 45.0], back),
    ];
    cut_off(&extrude_in(
        &frame([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        outline,
        vec![],
        0.0,
        40.0,
    ))
}

/// The arc's edge starting at a wall square to it, past which no edge runs on: the round ends flat on it.
#[test]
fn a_narrow_arc_from_a_square_wall_is_rounded_to_the_slanted_cut() {
    let b = from_a_wall();
    for size in SIZES {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = rounded(&b, &[on_arc()], size, TurnChoice::MitreFirst, proofs)
                .unwrap_or_else(|e| panic!("{size} {proofs:?}: {e:?}"));
            let (took, want) = (vol(&b) - vol(&done), along_arc(size));
            assert!(
                (took - want).abs() < 2e-5,
                "{size} {proofs:?}: {took} for {want}"
            );
            sound("the arc from a wall", &done);
        }
    }
}

fn cut_off(body: &Brep) -> Brep {
    let g = frame([0.0, 60.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let far = polygon(&[[20.0, 28.0], [30.0, 18.0], [30.0, 60.0], [-12.0, 60.0]]);
    cut(body, &extrude_in(&g, far, vec![], 0.0, 120.0))
}

/// Picked the other way round, mirrored, turned in space and with every face a spline, the part gives the same round.
#[test]
fn the_order_of_the_picks_the_side_a_turn_and_spline_faces_change_nothing() {
    for (side, turn, twin) in [
        (1.0, 0.0, false),
        (-1.0, 0.0, false),
        (1.0, 0.7, false),
        (1.0, 0.0, true),
    ] {
        let mut b = part_cut_at(side, true, turn);
        if twin {
            b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        }
        let [slope, arc] = [ON_SLOPE, on_arc()].map(|[x, y, z]| turned([side * x, y, z], turn));
        for (what, picks) in [
            ("slope first", vec![slope, arc]),
            ("arc first", vec![arc, slope]),
            ("arc", vec![arc]),
        ] {
            for r in [3.0, 3.5, 4.0] {
                let what = format!("{what}, {r}, side {side}, turned {turn}, splines {twin}");
                let want = if picks.len() == 1 {
                    along_arc(r)
                } else {
                    along_slope(r, true) + along_arc(r) + at_kink(r, TurnChoice::MitreFirst)
                };
                let done = rounded(&b, &picks, r, TurnChoice::MitreFirst, Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let took = vol(&b) - vol(&done);
                assert!((took - want).abs() < 2e-4, "{what}: {took} for {want}");
                sound(&what, &done);
            }
        }
    }
}

/// A grant that runs out on the way is refused as spent, wherever it does, and a stop ends the call.
#[test]
fn a_spent_budget_and_a_stop_end_the_round() {
    let b = part(true, 0.0);
    let ask = [BlendAsk {
        edges: edges_at(&b, &[ON_SLOPE, on_arc()]),
        size: Size::Radius(mm(3.5)),
        section: Section::Circle,
    }];
    let on = |limit: u64, stop: &Stop| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let done = blend_with(&b, &ask, &BlendOptions::default(), &mut cx);
        (done.map(|d| vol(&d.done.body)), scratch.charged())
    };
    let (made, work) = on(u64::MAX, &Stop::new());
    let want = made.unwrap();
    for part in 0..60 {
        match on(work / 60 * part, &Stop::new()).0 {
            Ok(got) => assert!((got - want).abs() < 1e-9, "{part}: {got} for {want}"),
            Err(e) => assert!(e.kind() == ErrorKind::Exhausted, "{part}: {e:?}"),
        }
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        on(u64::MAX, &stop).0.unwrap_err().kind(),
        ErrorKind::Cancelled
    );
}
