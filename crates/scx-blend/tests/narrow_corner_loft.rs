// Written for solidcorex. Apache-2.0.
//! Rounds on solids whose corners are 2.8 degrees wide: a square of side 20 with sides that are
//! arcs bowed in by 4, as the lab's `concave_square_loft` has at sag 4.
//!
//! **A side in two walls** (row PF8657). The base rounds of a side's two walls meet in a mitre at
//! its middle, and each one's rail on the base, run on past it, follows the arc to the far corner
//! and leaves the base there across the next side's edge. Nothing is built past the mitre, so
//! that is no overflow; the round was refused for it (`blend_unrolled`).
//!
//! **A corner's seam** (row PF8634). The centre of a ball of radius 0.1 in the loft's corner stands
//! 0.18 from the seam at the base and 0.32 at its middle, but 1.19 at 0.31 of the way, where the
//! seam bends most: there planes square to the seam pass each other before they reach the centre.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_make::loft::{Leave, LeaveRule, Loft, LoftEnd, LoftRules, Section as Profile, loft};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::Segment;

use crate::sc::{extrude_xy, frame, mm, p2, vol};

/// Half the square's side, and the arcs' radius.
const H: f64 = 10.0;
const R: f64 = 14.5;

fn sampled<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The square of arcs, counter-clockwise from (-H, -H); with `split` each side in two halves
/// about centres `e` either side of its axis, creased at its middle where `e` is not 0.
fn square(split: bool, e: f64) -> Vec<Segment> {
    // the -y side's right half: its centre is (e, yc)
    let yc = -H - (R * R - (H - e) * (H - e)).sqrt();
    let middle = [0.0, yc + (R * R - e * e).sqrt()];
    let halves = if split {
        vec![([-H, -H], middle, [-e, yc]), (middle, [H, -H], [e, yc])]
    } else {
        vec![([-H, -H], [H, -H], [0.0, yc])]
    };
    (0..4)
        .flat_map(|k| {
            let (s, c) = [(0.0, 1.0), (1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)][k];
            let at = move |[x, y]: [f64; 2]| p2(c * x - s * y, s * x + c * y);
            halves
                .clone()
                .into_iter()
                .map(move |(a, b, o)| Segment::arc(at(o), at(a), at(b), Sense::Reversed))
        })
        .collect()
}

/// The loft from the square (z 0) to the circle of radius 5 (z 20) as a design saved before
/// 2026-12-24 has it: its control points leaving at 15 and 30 degrees, a split side two curves.
fn lofted(split: bool) -> Brep {
    let level = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = Segment::circle(p2(0.0, 0.0), 5.0, Sense::Forward);
    let sections = [
        Profile::new(level(0.0), square(split, 0.0)),
        Profile::new(level(20.0), vec![circle]),
    ];
    let leave = |deg: f64| {
        LoftEnd::Leave(Leave {
            angle: deg.to_radians(),
            strength: 1.0,
        })
    };
    let how = Loft::new(LoftRules::as_saved())
        .with_ends(leave(15.0), leave(30.0))
        .with_leave_rule(LeaveRule::ControlPoints);
    sampled(|cx| loft(&sections, &how, cx)).unwrap().body
}

/// `body` with `edges` rounded `r`: one solid of `faces` faces, nothing found or left undecided.
fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64, faces: usize) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let done = sampled(|cx| blend(body, &[ask], cx)).unwrap().done.body;
    let report = sampled(|cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
    assert!(
        report.class == Class::Solid && report.is_clean() && report.undecided.is_empty(),
        "r {r}: {report:?}"
    );
    assert_eq!(done.faces().len(), faces, "r {r}");
    done
}

/// The edges both of whose ends are at a height `low` and `high` takes.
fn between(b: &Brep, low: impl Fn(f64) -> bool, high: impl Fn(f64) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let [a, c] = [e.start().point().z, e.end().point().z];
            low(a.min(c)) && high(a.max(c))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn base(b: &Brep) -> Vec<EdgeId> {
    let on = |z: f64| z.abs() < 1e-9;
    between(b, on, on)
}

/// The creased square's area where the arcs' radius is `rho`: eight times the part between the
/// -y half axis and the diagonal to (t, -t), the right half's arc below it.
fn area(rho: f64, e: f64) -> f64 {
    let yc = -H - (R * R - (H - e) * (H - e)).sqrt();
    let b = yc - e;
    let t = 0.5 * (-b - (b * b - 2.0 * (yc * yc + e * e - rho * rho)).sqrt());
    let f = |u: f64| 0.5 * (u * (rho * rho - u * u).sqrt() + rho * rho * fmath::asin(u / rho));
    8.0 * (-yc * t - (f(t - e) - f(-e)) - 0.5 * t * t)
}

/// A straight post on the square, each side in two walls 1.6 degrees off smooth, on their
/// NURBS forms. Truth: a round of the base by `r` cuts the section at `z = r (1 - sin a)` to the
/// post's with every arc's radius grown by `r (1 - cos a)`.
#[test]
fn a_mitred_base_rail_that_would_leave_at_the_far_corner_is_no_overflow() {
    const E: f64 = 0.2;
    const TALL: f64 = 5.0;
    let post = extrude_xy(square(true, E), Vec::new(), 0.0, TALL);
    let body = scx_bodyq::nurbs_twin(&post, &[]).unwrap().body;
    for r in [0.4, 0.8] {
        let done = rounded(&body, base(&body), r, 18);
        let n = 2000;
        let slice = |i: i32| {
            let a = FRAC_PI_2 * f64::from(i) / f64::from(n);
            area(R + r * (1.0 - fmath::cos(a)), E) * r * fmath::cos(a)
        };
        let inner: f64 = (1..n)
            .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * slice(i))
            .sum();
        let want =
            area(R, E) * (TALL - r) + (slice(0) + inner + slice(n)) * FRAC_PI_2 / f64::from(3 * n);
        // the rounds' nets, no larger than four quarter tubes on the 22.1 long sides, lie within
        // half the resolution of the tori
        let off = 4.0 * 22.1 * FRAC_PI_2 * r * 5e-6;
        let v = vol(&done);
        assert!((v - want).abs() <= off, "r {r}: {v} against {want}");
    }
}

/// The loft itself, each side in two walls, its base rounded 0.8: the body lost. solidcore lofts a
/// split side as two unjoined curves, another body, so the volume held here is scx's own from
/// before the loss.
#[test]
fn the_split_lofts_base_round_builds_again() {
    let body = lofted(true);
    let done = rounded(&body, base(&body), 0.8, 18);
    let v = vol(&done);
    assert!((v - 6_699.164_169_353).abs() < 1e-6, "{v}");
}

/// The unsplit loft's four corner seams rounded 0.1. solidcore lofts the same body to 1e-9 and
/// rounds it to 21131.416980727. The four rounds, each less than 1 wide on a seam shorter than 40,
/// lie within the traces' 5e-6 of the ball's.
#[test]
fn a_small_round_on_a_seam_that_bends_between_its_ends_builds() {
    let body = lofted(false);
    let seams = between(&body, |z| z.abs() < 1e-9, |z| (z - 20.0).abs() < 1e-9);
    assert_eq!(seams.len(), 4);
    let v = vol(&rounded(&body, seams, 0.1, 10));
    assert!((v - 21_131.416_980_727).abs() < 4.0 * 40.0 * 5e-6, "{v}");
}
