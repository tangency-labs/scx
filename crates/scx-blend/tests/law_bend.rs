// Written for solidcorex. Apache-2.0.
//! A rolling ball of varying radius along one smooth edge whose curvature jumps inside it (row
//! `PF6966`): a prism 10 high whose front is one spline, `y = 0.01 (x - 20)^2` to x = 20, then
//! `y = 0.05 (x - 20)^2` to x = 28, into the material or out of it, its two ends square to it.
//!
//! The ball's centre runs at `1 - 0.02 r` of the edge's own speed before x = 20 and at `1 - 0.1 r`
//! of it after (`1 + 0.02 r` and `1 + 0.1 r` bending out), so the ball there touches the round before and
//! the round after on two circles through the same two feet, as at the joint of a line and an
//! arc (`law_chain.rs`): apart, with the ball's own zone between them, or past each other.
//!
//! The law runs evenly in the edge's length (row `PF5833`), 29.307 of it with 20.521 before the
//! jump. The volumes are apart from both kernels: over each point near the edge the prism is left up
//! to the highest ball of the law (carried on past both ends), integrated by the midpoint rule
//! at 80, 160 and 320 divisions a side and extrapolated. The last two answers agree within 4e-5
//! at 5 to 1 and 5e-6 at the others.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::{LawRound, Measure, Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The Bézier cubic of the parabola from `a` to `b` whose end tangents meet at `m`.
fn parabola(a: Point2, m: Point2, b: Point2) -> Segment {
    let toward = |p: Point2| p + (m - p) * (2.0 / 3.0);
    Segment::cubic(a, toward(a), toward(b), b)
}

/// The prism, its front bending into the material (`side` 1) or out of it (-1).
fn prism(side: f64) -> Brep {
    let p = Point2::new;
    let (start, joint, end) = (p(0.0, 4.0 * side), p(20.0, 0.0), p(28.0, 3.2 * side));
    // the two ends, square to the front, up to y = 20
    let right = p(28.0 - 0.8 * side * (20.0 - end.y), 20.0);
    let left = p(0.4 * side * (20.0 - start.y), 20.0);
    let segs = vec![
        parabola(start, p(10.0, 0.0), joint),
        parabola(joint, p(24.0, 0.0), end),
        Segment::line(end, right),
        Segment::line(right, left),
        Segment::line(left, start),
    ];
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let joins = vec![vec![false, true, false, false, false]];
    let span = Span::new(mm(0.0), mm(10.0));
    with_cx(Proofs::Sample, |cx| {
        extrude_joined(&region, &joins, &Frame::WORLD, span, cx)
    })
    .unwrap()
    .body
}

/// The prism's front top edge rounded from radius `r[0]` at x = 0 to `r[1]` at the other end:
/// the body's volume and faces, the full check finding nothing (a net that folds among it, row
/// `PF7894`) and leaving nothing open, and the contract kept.
///
/// `twin`: on the prism with every face its exact NURBS image.
fn rounded(side: f64, r: [f64; 2], proofs: Proofs, twin: bool) -> Result<(f64, usize), String> {
    by_law(side, 1, &[0.0, 0.0, 1.0, 1.0], &r, false, proofs, twin)
}

/// [`rounded`] by the law of `degree` on `knots` with the radii `r`, run from the front's other
/// end where `back`.
fn by_law(
    side: f64,
    degree: usize,
    knots: &[f64],
    r: &[f64],
    back: bool,
    proofs: Proofs,
    twin: bool,
) -> Result<(f64, usize), String> {
    let mut body = prism(side);
    if twin {
        body = nurbs_twin(&body, &[]).unwrap().body;
    }
    let front: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = curve.point(interval.mid());
            (m.z - 10.0).abs() < 1e-9 && m.y.abs() < 3.0 && m.x > 5.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(front.len(), 1, "the front is one edge");
    let from = body
        .vertices()
        .find(|v| {
            let q = v.point();
            let end = if back { (28.0, 3.2) } else { (0.0, 4.0) };
            (q.x - end.0).abs() < 1e-9 && (q.y - end.1 * side).abs() < 1e-9 && q.z > 9.0
        })
        .unwrap()
        .id();
    let ball = LawRound::RollingBall;
    let r: Vec<Length> = r.iter().copied().map(mm).collect();
    let law = EdgeLaw::bspline(Measure::Radius, ball, degree, knots, &r, from).unwrap();
    let ask = BlendAsk {
        edges: front,
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = with_cx(proofs, |cx| {
        blend_with(&body, &[ask], &BlendOptions::default(), cx)
    })
    .map_err(|e| format!("{e:?}"))?
    .done
    .body;
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    if found.class != Class::Solid || !found.list.is_empty() || !found.undecided.is_empty() {
        let (list, open) = (&found.list, &found.undecided);
        return Err(format!("{:?} {list:?} {open:?}", found.class));
    }
    with_cx(proofs, |cx| {
        scx_check::contract(&out, cx, Contacts::Refused)
    })
    .map_err(|e| format!("{e:?}"))?;
    let v = volume(
        &out,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("{e:?}"))?;
    Ok((v.value, out.faces().count()))
}

/// Holds the prism rounded by each law to the balls' volume, with `apart` rounds that leave the
/// ball's zone between them (a face more) and the others that cross, in both proof modes.
fn holds(side: f64, cases: &[([f64; 2], f64, bool)]) {
    for &(r, want, apart) in cases {
        for (proofs, twin) in [
            (Proofs::Sample, false),
            (Proofs::Prove, false),
            (Proofs::Sample, true),
            (Proofs::Prove, true),
        ] {
            let got = rounded(side, r, proofs, twin);
            // the prism's six faces, a round either side of the jump and the zone
            let faces = 8 + usize::from(apart);
            assert!(
                got.as_ref()
                    .is_ok_and(|(v, n)| (v - want).abs() < 1e-4 && *n == faces),
                "{r:?} bending {side}, {proofs:?}, twin {twin}: want {want} and {faces} faces, got {got:?}"
            );
        }
    }
}

/// Into the material the centre slows down: a rising radius rises faster after the jump, and the
/// two rounds stand apart; a falling one crosses.
#[test]
fn a_law_on_an_edge_that_bends_in_faster_takes_the_balls_volume() {
    holds(
        1.0,
        &[
            ([2.0, 3.0], 3_568.206_611, true),
            ([3.0, 2.0], 3_567.895_731, false),
            ([1.0, 5.0], 3_545.580_294, true),
            ([5.0, 1.0], 3_543.588_048, false),
        ],
    );
}

/// Out of it the centre speeds up, and the two are the other way about.
#[test]
fn a_law_on_an_edge_that_bends_out_faster_takes_the_balls_volume() {
    holds(
        -1.0,
        &[
            ([2.0, 3.0], 9_216.159_536, false),
            ([3.0, 2.0], 9_216.470_052, true),
            ([1.0, 5.0], 9_189.285_001, false),
            ([5.0, 1.0], 9_191.228_418, true),
        ],
    );
}

/// A law so slight that the two circles stand apart, or run past each other, by less than the
/// resolution (1e-5) leaves neither the ball's zone nor a crossing: the two rounds meet in one
/// edge. Just past it the zone is a face. The middles stand `(sqrt(2) - 1) r r' (1 / a - 1 / b)`
/// apart to the first order, `a` and `b` the centre's speeds after and before: 7.1e-6 and
/// 1.18e-5 bending in, -7.3e-6 and -1.09e-5 bending out.
/// Bending out both sides of the resolution have 8 faces: the crossing's edge is there or the one
/// circle's, and what is held is that both build and take the balls' volume.
///
/// The volume is the prism's less Pappus' `(1 - pi / 4) r^2 - k (5 / 6 - pi / 4) r^3` along the
/// front, `k` its curvature into the material; the ball's section parts from the square one by
/// the radius's rate squared, under 1e-8 of that here.
#[test]
fn a_zone_narrower_than_the_resolution_is_one_edge() {
    let slight = |side: f64, by: f64, want: f64, apart: bool| {
        holds(side, &[([2.0, 2.0 + by], want, apart)]);
    };
    slight(1.0, 0.0012, 3_582.272_663, false);
    slight(1.0, 0.0020, 3_582.262_917, true);
    slight(-1.0, 0.0020, 9_231.371_972, false);
    slight(-1.0, 0.0030, 9_231.358_980, false);
}

/// The slight law of the same row, its circles past the resolution apart.
#[test]
fn a_slight_law_on_a_bend_takes_the_balls_volume() {
    holds(1.0, &[([2.0, 2.05], 3_581.673_621, true)]);
    holds(-1.0, &[([2.0, 2.05], 9_230.743_298, false)]);
}

/// The radius `2 + u^2`, `u` the share of the length, in two quadratic pieces that meet smoothly
/// at `u = 1/2`: the front is cut there and at the jump (`u = 0.70`), which lies on the second
/// piece from the front's start and on the first from its other end. A round for each of the
/// three parts and the ball's zone at the jump. The volume is the module's integral of this law,
/// its last two answers 2e-6 apart.
#[test]
fn a_bend_is_cut_on_the_piece_of_the_law_that_holds_it() {
    let knots = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
    for (r, back) in [([2.0, 2.0, 2.5, 3.0], false), ([3.0, 2.5, 2.0, 2.0], true)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = by_law(1.0, 2, &knots, &r, back, proofs, false);
            assert!(
                got.as_ref()
                    .is_ok_and(|(v, n)| (v - 3_573.094_920).abs() < 1e-4 && *n == 10),
                "{r:?} back {back}, {proofs:?}: got {got:?}"
            );
        }
    }
}

/// Two changes of slope along the curved front, before the jump and after it. 0.02 of the edge's
/// parameter apart (0.56 in x) the piece between keeps its middle and the round builds. 0.006
/// apart (0.17) the crossing at one change lies past the zone's circle at the other there, and
/// the round is refused by that (row `PF13656`), on planes and on spline faces. The volumes are
/// the module's integral of these laws by Gauss' rule, its last two answers 6e-6 apart; a law with
/// corners inside the edge runs evenly in the edge's parameter, here x.
#[test]
fn two_changes_of_slope_on_a_bend_build_or_are_refused_by_name() {
    for (side, at, want) in [
        (1.0, 0.34, 3_541.226_027),
        (1.0, 0.82, 3_534.765_469),
        (-1.0, 0.34, 9_187.881_288),
        (-1.0, 0.82, 9_180.694_488),
    ] {
        for (proofs, twin) in [
            (Proofs::Sample, false),
            (Proofs::Prove, false),
            (Proofs::Sample, true),
            (Proofs::Prove, true),
        ] {
            let run = |g: f64| {
                let knots = [0.0, 0.0, at, at + g, 1.0, 1.0];
                by_law(side, 1, &knots, &[3.5, 3.5, 3.3, 3.0], false, proofs, twin)
            };
            let (near, apart) = (run(0.006), run(0.02));
            assert!(
                near.as_ref().is_err_and(|e| e.contains("LawCornersCross")),
                "{side} {at} {proofs:?}, twin {twin}: {near:?}"
            );
            assert!(
                apart.as_ref().is_ok_and(|(v, _)| (v - want).abs() < 5e-5),
                "{side} {at} {proofs:?}, twin {twin}: want {want}, got {apart:?}"
            );
        }
    }
}
