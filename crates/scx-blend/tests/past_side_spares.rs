// Written for solidcorex. Apache-2.0.
//! A round of a changing radius that runs past a plate's back side, in one call with another blend
//! behind the plate (row `PF13310`, #4043). The part is filled up behind the plate for the round
//! and the filling is cut away again; the cut takes nothing of the other blend.
//!
//! The volumes come from the part's own, the round's on the plate alone (`law_chain.rs`, an
//! integral) and the other blend's closed form: the two lie apart.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, EdgeLaw, InsertError, Overflow, RollWhy, Size, blend_with,
};
use scx_bodyq::nurbs_twin_of;
use scx_brep::Brep;
use scx_brep::op::Settings;
use scx_num::cert::Proofs;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::b5::{
    chamfer_ask, face_at, full_clean, full_clean_sampled, moved, round_ask, with_settings,
};
use crate::sc::{block, edges_at, extrude_xy, mm, p2, p3, union, vertex_at, vol};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// What the round 2 to 5.5 at 0.47 and back to 2 leaves of the plate alone (`law_chain.rs`).
const LEFT: f64 = 1_748.906_365;

/// The box from `lo` to `hi`.
fn bx(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    block(lo, [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]])
}

/// The plate: 40 by 5 by 10 less its two front corners, rounded by 5; its back side at y 5 at x 0
/// and at `back` at x 40.
fn plate(back: f64) -> Brep {
    let p = p2;
    extrude_xy(
        vec![
            Segment::arc(p(5.0, 5.0), p(0.0, 5.0), p(5.0, 0.0), Sense::Forward),
            Segment::line(p(5.0, 0.0), p(35.0, 0.0)),
            Segment::arc(p(35.0, 5.0), p(35.0, 0.0), p(40.0, 5.0), Sense::Forward),
            Segment::line(p(40.0, 5.0), p(40.0, back)),
            Segment::line(p(40.0, back), p(0.0, 5.0)),
        ]
        .into_iter()
        .filter(|s| (s.end() - s.start()).length() > 1e-9)
        .collect(),
        vec![],
        0.0,
        10.0,
    )
}

/// The plate on a base, a wall `gap` behind it and a ledge over it from z `ledge`.
fn under_a_ledge(gap: f64, ledge: f64) -> Brep {
    let y = 10.0 + gap;
    let base = bx([-5.0, -5.0, -5.0], [45.0, y, 0.0]);
    let wall = bx([-5.0, 5.0 + gap, -5.0], [45.0, y, ledge + 5.0]);
    let over = bx([-5.0, -5.0, ledge], [45.0, y, ledge + 5.0]);
    union(&union(&union(&plate(5.0), &base), &wall), &over)
}

/// The round along the plate's top front, of the radii `radii` at `knots`, straight between.
fn top_round(b: &Brep, knots: &[f64], radii: &[f64], place: &Affine) -> BlendAsk {
    let at = |p: [f64; 3]| {
        let q = place.apply(p3(p));
        [q.x, q.y, q.z]
    };
    let k = 5.0 - 5.0 * 0.5_f64.sqrt();
    let picks = [[k, k, 10.0], [20.0, 0.0, 10.0], [40.0 - k, k, 10.0]].map(at);
    let radii: Vec<_> = radii.iter().map(|&r| mm(r)).collect();
    let from = vertex_at(b, at([0.0, 5.0, 10.0]));
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        knots,
        &radii,
        from,
    );
    BlendAsk {
        edges: edges_at(b, &picks),
        size: Size::law(law.unwrap()),
        section: Section::Circle,
    }
}

const KNOTS: [f64; 5] = [0.0, 0.0, 0.47, 1.0, 1.0];
const RADII: [f64; 3] = [2.0, 5.5, 2.0];

fn other(b: &Brep, at: &[[f64; 3]], round: bool, size: f64) -> BlendAsk {
    let edges = edges_at(b, at);
    if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    }
}

fn blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    with_settings(&settings, |cx| {
        blend_with(b, asks, &BlendOptions::default(), cx).map(|d| d.done.body)
    })
}

/// What a round or chamfer of `size` along 50 mm of a square inside corner adds.
fn adds(round: bool, size: f64) -> f64 {
    50.0 * size * size * if round { 1.0 - 0.25 * PI } else { 0.5 }
}

fn plate_alone() -> f64 {
    2_000.0 - 500.0 * (1.0 - 0.25 * PI)
}

/// What the round takes of the plate.
fn takes() -> f64 {
    plate_alone() - LEFT
}

type Ask<'a> = &'a dyn Fn(&Brep) -> BlendAsk;

/// `b` blended by the two asks in one call, listed either way round, with full and with sampled
/// proofs: the volume `want` each time, and one clean solid (with full proofs checked the first way).
fn holds(what: &str, b: &Brep, [top, other]: [Ask<'_>; 2], want: f64) {
    for proofs in MODES {
        for (k, asks) in [[top(b), other(b)], [other(b), top(b)]].iter().enumerate() {
            let out =
                blended(b, asks, proofs).unwrap_or_else(|e| panic!("{what} {proofs:?}: {e:?}"));
            match proofs {
                Proofs::Sample => full_clean_sampled(&out, what),
                // the slow check once: the other way round is held to the same volume
                _ if k == 0 => full_clean(&out, what),
                _ => {}
            }
            let v = vol(&out);
            assert!(
                (v - want).abs() < 2e-5,
                "{what} {proofs:?}: {v}, not {want}"
            );
        }
    }
}

/// The volume of `b` blended by `first`, and the result by `then`.
fn in_two_calls(b: &Brep, first: Ask<'_>, then: Ask<'_>) -> f64 {
    let step = blended(b, &[first(b)], Proofs::Sample).unwrap();
    vol(&blended(&step, &[then(&step)], Proofs::Sample).unwrap())
}

/// One call of the two asks is refused, by the name of an edge of the round `top`.
fn refused(what: &str, b: &Brep, [top, other]: [Ask<'_>; 2]) {
    for proofs in MODES {
        for asks in [[top(b), other(b)], [other(b), top(b)]] {
            let e = blended(b, &asks, proofs).unwrap_err();
            let InsertError::Unrolled {
                overflow,
                why: RollWhy::Partway,
            } = &e
            else {
                panic!("{what} {proofs:?}: {e:?}");
            };
            let Overflow::Off { edge, .. } = **overflow else {
                panic!("{what} {proofs:?}: {e:?}");
            };
            assert!(top(b).edges.contains(&edge), "{what} {proofs:?}: {e:?}");
        }
    }
}

fn round(b: &Brep) -> BlendAsk {
    top_round(b, &KNOTS, &RADII, &Affine::IDENTITY)
}

/// The shapes and sizes of the report, and the two calls in either order.
#[test]
fn a_ledges_blend_behind_the_plate_is_whole() {
    for (gap, ledge, rounded, size) in [
        (4.0, 13.0, true, 3.5),
        (4.0, 13.0, false, 3.5),
        (5.0, 13.0, false, 4.5),
        (6.0, 14.0, false, 5.5),
        (6.0, 14.0, true, 5.5),
        (6.0, 17.0, false, 6.0),
    ] {
        let what = format!("gap {gap}, ledge {ledge}, {rounded} {size}");
        let b = under_a_ledge(gap, ledge);
        let at = [[-4.0, 5.0 + gap, ledge]];
        let edge = |b: &Brep| other(b, &at, rounded, size);
        let want = vol(&b) - takes() + adds(rounded, size);
        holds(&what, &b, [&round, &edge], want);
        for v in [
            in_two_calls(&b, &round, &edge),
            in_two_calls(&b, &edge, &round),
        ] {
            assert!((v - want).abs() < 2e-5, "{what}: {v}, not {want}");
        }
    }
}

/// The chamfer low over the filling, and one that comes down past its top beside it.
#[test]
fn a_blend_close_to_the_filling_is_whole() {
    for (gap, ledge, size) in [(3.3, 10.5, 0.5), (3.5, 12.0, 1.5), (4.0, 11.0, 1.5)] {
        let b = under_a_ledge(gap, ledge);
        let edge = |b: &Brep| other(b, &[[-4.0, 5.0 + gap, ledge]], false, size);
        let want = vol(&b) - takes() + adds(false, size);
        holds(
            &format!("gap {gap}, ledge {ledge}"),
            &b,
            [&round, &edge],
            want,
        );
    }
}

/// A chamfer that stands in the filling itself is one with it: refused, though the two apart build.
#[test]
fn a_blend_in_the_filling_is_refused_by_name() {
    let b = under_a_ledge(4.0, 12.0);
    let edge = |b: &Brep| other(b, &[[-4.0, 9.0, 12.0]], false, 3.5);
    refused("ledge at 12", &b, [&round, &edge]);
    let want = vol(&b) - takes() + adds(false, 3.5);
    let v = in_two_calls(&b, &round, &edge);
    assert!((v - want).abs() < 2e-5, "{v}, not {want}");
}

/// The part turned about a slanted axis, and with the ledge's two faces as spline copies.
#[test]
fn a_turned_part_and_spline_copies_are_the_same() {
    let b = under_a_ledge(4.0, 13.0);
    let want = vol(&b) - takes() + adds(false, 3.5);
    let turn = Affine::rotation(Point3::new(3.0, -2.0, 1.0), Vec3::new(1.0, 2.0, 3.0), 0.7);
    let turn = turn.unwrap();
    let turned = |b: &Brep| top_round(b, &KNOTS, &RADII, &turn);
    let q = turn.apply(p3([-4.0, 9.0, 13.0]));
    let edge = |b: &Brep| other(b, &[[q.x, q.y, q.z]], false, 3.5);
    holds("turned", &moved(&b, &turn), [&turned, &edge], want);

    let edge = |b: &Brep| other(b, &[[-4.0, 9.0, 13.0]], false, 3.5);
    let of = [[-4.0, 9.0, 12.0], [-4.0, 8.0, 13.0]].map(|q| face_at(&b, p3(q)));
    let nets = nurbs_twin_of(&b, &of).unwrap().body;
    holds("ledge of nets", &nets, [&round, &edge], want);
}

/// A peg that hangs from the ledge over the filling, chamfered where it starts, and a rib across the
/// ledge: material of theirs all round and on one side.
#[test]
fn a_peg_and_a_second_wall_over_the_filling_keep_theirs() {
    let whole = under_a_ledge(6.0, 13.0);
    let peg = union(&whole, &bx([17.0, 6.0, 11.0], [21.0, 8.0, 13.0]));
    let root = |b: &Brep| {
        let at = [
            [17.0, 7.0, 13.0],
            [21.0, 7.0, 13.0],
            [19.0, 6.0, 13.0],
            [19.0, 8.0, 13.0],
        ];
        other(b, &at, false, 0.75)
    };
    // along the peg's 12 mm and at its four corners, a pyramid each
    let ring = 12.0 * 0.5 * 0.75 * 0.75 + 4.0 * 0.75 * 0.75 * 0.75 / 3.0;
    holds("peg", &peg, [&round, &root], vol(&peg) - takes() + ring);

    let rib = union(&whole, &bx([14.0, 6.0, 11.0], [15.0, 12.0, 14.0]));
    let side = |b: &Brep| other(b, &[[15.0, 8.0, 13.0]], false, 1.0);
    holds("rib", &rib, [&round, &side], vol(&rib) - takes() + 2.5);
}

/// A post through the filling: no filling is made there, and the round is refused.
#[test]
fn a_post_in_the_fillings_place_is_refused_by_name() {
    let b = union(
        &under_a_ledge(6.0, 13.0),
        &bx([17.0, 6.0, 0.0], [21.0, 8.0, 13.0]),
    );
    let root = |b: &Brep| other(b, &[[17.0, 7.0, 13.0]], false, 0.75);
    refused("post", &b, [&round, &root]);
}

/// The plate's back side at an angle: as in two calls.
#[test]
fn a_plate_with_a_slanted_back_is_the_same() {
    let b = union(&plate(5.5), &under_a_ledge(6.0, 13.0));
    let edge = |b: &Brep| other(b, &[[-4.0, 11.0, 13.0]], false, 5.0);
    let want = in_two_calls(&b, &round, &edge);
    holds("slanted back", &b, [&round, &edge], want);
}

/// The round in the corner at a boss's foot, wider there than the step it stands on, before a low
/// ledge: what the round adds past the step goes, what the ledge's blend adds stays.
#[test]
fn a_foot_round_wider_than_its_step_spares_a_ledge() {
    let k = 5.0 - 5.0 * 0.5_f64.sqrt();
    let foot = |b: &Brep| {
        let from = vertex_at(b, [0.0, 5.0, 0.0]);
        let kind = LawRound::RollingBall;
        let law = EdgeLaw::bspline(Measure::Radius, kind, 1, &KNOTS, &RADII.map(mm), from);
        BlendAsk {
            edges: edges_at(b, &[[k, k, 0.0], [20.0, 0.0, 0.0], [40.0 - k, k, 0.0]]),
            size: Size::law(law.unwrap()),
            section: Section::Circle,
        }
    };
    for (gap, ledge, size) in [(4.0, 5.0, 3.0), (4.0, 7.0, 3.5), (6.0, 5.0, 4.0)] {
        let front = -5.0 - gap;
        let b = [
            bx([-20.0, 5.0, 0.0], [60.0, 20.0, 10.0]),
            bx([-20.0, -5.0, -10.0], [60.0, 20.0, 0.0]),
            bx([-20.0, -20.0, -15.0], [60.0, 20.0, -10.0]),
            bx([-20.0, front - 5.0, -15.0], [60.0, front, ledge + 3.0]),
            bx([-20.0, front - 5.0, ledge], [60.0, -5.5, ledge + 3.0]),
        ]
        .iter()
        .fold(plate(5.0), |a, x| union(&a, x));
        let one = vol(&blended(&b, &[foot(&b)], Proofs::Sample).unwrap());
        for rounded in [true, false] {
            let edge = |b: &Brep| other(b, &[[-18.0, front, ledge]], rounded, size);
            // the ledge is 80 long
            let want = one + 1.6 * adds(rounded, size);
            let what = format!("gap {gap}, ledge {ledge}, {rounded} {size}");
            holds(&what, &b, [&foot, &edge], want);
        }
    }
}

/// A plate whose round is widest at its free end, and a post that hangs from the ledge past that
/// end: the chamfer where it starts stays whole over the filling, and refused where it comes down
/// to it.
#[test]
fn a_post_past_the_plates_end_keeps_its_chamfer() {
    let top = |b: &Brep| {
        let from = vertex_at(b, [0.0, 0.0, 10.0]);
        let radii = [2.0, 2.5, 5.5].map(mm);
        let knots = [0.0, 0.0, 0.5, 1.0, 1.0];
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            1,
            &knots,
            &radii,
            from,
        );
        BlendAsk {
            edges: edges_at(b, &[[20.0, 0.0, 10.0]]),
            size: Size::law(law.unwrap()),
            section: Section::Circle,
        }
    };
    // at 41 the chamfer comes down to the filling at 2: close under it, there, and close over it
    for (x, size, builds) in [
        (40.5, 0.4, true),
        (40.5, 1.4, true),
        (41.0, 1.99998, true),
        (41.0, 2.0, false),
        (41.0, 2.00002, false),
    ] {
        let b = [
            bx([-5.0, -5.0, -5.0], [50.0, 20.0, 0.0]),
            bx([-5.0, 15.0, -5.0], [50.0, 20.0, 16.0]),
            bx([-5.0, -5.0, 11.0], [50.0, 20.0, 16.0]),
            bx([x, 6.3, 5.0], [x + 2.0, 6.9, 11.0]),
        ]
        .iter()
        .fold(bx([0.0; 3], [40.0, 5.0, 10.0]), |a, p| union(&a, p));
        let at = [
            [x, 6.6, 11.0],
            [x + 2.0, 6.6, 11.0],
            [x + 1.0, 6.3, 11.0],
            [x + 1.0, 6.9, 11.0],
        ];
        let root = |b: &Brep| other(b, &at, false, size);
        let what = format!("post at {x}, {size}");
        if !builds {
            refused(&what, &b, [&top, &root]);
            continue;
        }
        let one = vol(&blended(&b, &[top(&b)], Proofs::Sample).unwrap());
        // along the post's 5.2 mm and at its four corners
        let ring = 2.6 * size * size + 4.0 * size * size * size / 3.0;
        holds(&what, &b, [&top, &root], one + ring);
    }
}
