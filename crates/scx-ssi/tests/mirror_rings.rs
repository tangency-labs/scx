// Written for solidcorex. Apache-2.0.
//! PF8508: the rounds of two of a ball's rims, seen alike from its centre, are ring tori that
//! mirror each other and only just cross (`general::mirror_rings`). Truth: they meet in the mirror
//! plane, from one of the two points where the rims cross on the ball to the other, and there
//! alone, however short that line and however thin the lens beside it.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::FRAC_PI_2;
use core::f64::consts::TAU;

use common::{Side, frame, p, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, cbrt, cos, hypot, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::{CurveBound, in_closed_form};
use scx_ssi::{Answer, SsiError, intersect};

/// The case's: a cube of half side 10 cut by a ball, every rim rounded by `s`.
const HALF: f64 = 10.0;
const BALL: f64 = 13.75;
const ZONE: f64 = 1e-5;

/// The size the rims' rounds meet at.
fn meet() -> f64 {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    (HALF - BALL * h) / (1.0 - h)
}

/// Three axes square to each other, and the ball's centre.
type Place = ([Vec3; 3], Point3);

fn plain() -> Place {
    (
        [v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0)],
        p(0.0, 0.0, 0.0),
    )
}

/// Turned by `a` about `z` and then by `b` about `x`, and moved.
fn turned(a: f64, b: f64) -> Place {
    let of = |q: Vec3| {
        let r = v(
            cos(a) * q.x - sin(a) * q.y,
            sin(a) * q.x + cos(a) * q.y,
            q.z,
        );
        v(
            r.x,
            cos(b) * r.y - sin(b) * r.z,
            sin(b) * r.y + cos(b) * r.z,
        )
    };
    let (axes, _) = plain();
    (axes.map(of), p(3.7, -11.3, 5.9))
}

/// The round of size `s` of the rim on the face towards `axis`, from the rim on the face to
/// the rim on the ball, its major radius `more` over the rim's.
fn round(o: Point3, axis: Vec3, x: Vec3, s: f64, sense: Sense, more: f64) -> Side {
    let low = HALF - s;
    let big = ((BALL - s) * (BALL - s) - low * low).sqrt();
    let f = frame(o + axis * low, axis * sense.sign(), x);
    torus(
        f,
        big + more,
        s,
        sense,
        [0.0, TAU],
        [atan2(low, big), FRAC_PI_2],
    )
}

fn ask(a: &Side, b: &Side) -> Result<Answer, SsiError> {
    let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
    let acc = Accuracy::new(Length::from_mm(ZONE)).unwrap();
    intersect(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [acc, acc],
        res,
        res.approx(),
        &mut Budget::new(2_000_000),
        &Stop::new(),
    )
}

/// The one line of the rounds `past` over the size they meet at.
fn line(past: f64, (axes, o): Place, senses: [Sense; 2]) {
    let what = format!("{past:e} past, {axes:?} {senses:?}");
    let s = meet() + past;
    let [x, y, z] = axes;
    // the tubes' seams away from the line
    let a = round(o, x, -z, s, senses[0], 0.0);
    let b = round(o, z, -x, s, senses[1], 0.0);
    let got = ask(&a, &b).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let Answer::Traced(t) = got else {
        panic!("{what}: {got:?}")
    };
    assert_eq!(t.branches.len(), 1, "{what}: {:?}", t.branches);
    assert!(t.touches.is_empty() && t.coincident.is_empty(), "{what}");
    assert_eq!(t.owed, None, "{what}");
    let br = &t.branches[0];
    let CurveBound::ToIntersection(claim) = br.certificate.curve else {
        panic!("{what}: {:?}", br.certificate)
    };
    assert!(claim.mm() <= 0.5 * ZONE, "{what}: {claim:?}");
    let pts: Vec<Point3> = br
        .curve
        .points()
        .iter()
        .map(|q| p(q[0], q[1], q[2]))
        .collect();
    for q in &pts {
        let off = *q - o;
        let off_plane = (off.dot(x) - off.dot(z)).abs() * core::f64::consts::FRAC_1_SQRT_2;
        assert!(off_plane <= claim.mm(), "{what}: {off_plane} off the plane");
    }
    // the rims' height on the ball, and where the two cross
    let foot = (HALF - s) * BALL / (BALL - s);
    let tip = (BALL * BALL - 2.0 * foot * foot).sqrt();
    let ends = [pts[0], pts[pts.len() - 1]].map(|q| (q - o).dot(y));
    let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
    // along the rims, which cross there at a slope of about `tip / foot`, a rounding of the
    // extents' sides moves an end by that much more
    let near = 1e-12 * BALL / tip + claim.mm();
    assert!(
        (lo + tip).abs() <= near && (hi - tip).abs() <= near,
        "{what}: {ends:?} for {tip}"
    );
}

/// The last crosses near as steeply as the form is asked for; past it the march answers.
const SIZES: [f64; 7] = [1e-4, 3e-4, 1e-3, 3e-3, 7e-3, 0.0533, 0.1];

#[test]
fn rounds_that_only_just_cross_meet_in_one_line() {
    for past in SIZES {
        line(past, plain(), [Sense::Forward; 2]);
        line(past, plain(), [Sense::Forward, Sense::Reversed]);
    }
}

#[test]
fn they_do_at_any_turn_and_place() {
    for (a, b) in [(0.3, 0.0), (0.7, 1.9), (2.6, -0.4)] {
        for past in SIZES {
            line(past, turned(a, b), [Sense::Forward; 2]);
        }
    }
}

/// Tori of one size but for a step of a micrometre's thousandth are no mirror pair: whatever is
/// answered lies on both, or it is a refusal.
#[test]
fn a_pair_a_step_off_is_never_a_wrong_curve() {
    let ([x, _, z], o) = plain();
    for more in [1e-12, 1e-9, 1e-6] {
        for past in [1e-3, 0.0533] {
            let s = meet() + past;
            let a = round(o, x, -z, s, Sense::Forward, 0.0);
            let b = round(o, z, -x, s, Sense::Forward, more);
            let Ok(Answer::Traced(t)) = ask(&a, &b) else {
                continue;
            };
            let low = HALF - s;
            let big = ((BALL - s) * (BALL - s) - low * low).sqrt();
            for br in &t.branches {
                let claim = br.certificate.curve.to_surfaces().mm();
                for q in br.curve.points() {
                    let q = p(q[0], q[1], q[2]) - o;
                    for (axis, big) in [(x, big), (z, big + more)] {
                        let w = q.dot(axis);
                        let rho = (q - axis * w).length();
                        let off = (hypot(rho - big, w - low) - s).abs();
                        assert!(
                            off <= claim + 1e-12,
                            "{more:e} {past:e}: {off} over {claim}"
                        );
                    }
                }
            }
        }
    }
}

/// Two equal tori that touch at (10, 0, 10) + (r, 0, r) / sqrt 2 and cross along the mirror plane
/// through it. One moved by `d` along the other's axis is no mirror image any more. Subtracting
/// the two equations, a common point has `d (d - 2 (z - 10)) = 20 y^2 (g(z - d) - g(x))` with `|g'|
/// <= 1/200` there, so within `c` of the touch `1.4 |d| < c^3 / 5`: the nearest crossing is a cube
/// root away, however small `d`, and that is the least a bound beside the touch may claim.
#[test]
fn a_contact_that_an_offset_opens_is_never_claimed_nearer_than_it_is() {
    let to = |d: f64| {
        let over = ([0.0, TAU], [core::f64::consts::FRAC_PI_4 - 1e-7, FRAC_PI_2]);
        let ring = |o: Point3, z: Vec3, x: Vec3| {
            torus(frame(o, z, x), 10.0, 1.0, Sense::Forward, over.0, over.1)
        };
        [
            ring(p(10.0, 0.0, d), v(1.0, 0.0, 0.0), v(0.0, 0.0, -1.0)),
            ring(p(0.0, 0.0, 10.0), v(0.0, 0.0, 1.0), v(-1.0, 0.0, 0.0)),
        ]
    };
    let claims = |d: f64| {
        let [a, b] = to(d);
        [ask(&a, &b), ask(&b, &a)].map(|got| match got {
            Ok(Answer::Traced(t)) => t
                .branches
                .iter()
                .filter_map(|b| match b.certificate.curve {
                    CurveBound::ToIntersection(c) => Some(c.mm()),
                    CurveBound::ToSurfaces(_) => None,
                })
                .collect(),
            _ => Vec::new(),
        })
    };
    let form = |d: f64| {
        let ([a, b], res) = (to(d), Resolution::new(Length::from_mm(ZONE)).unwrap());
        [[&a, &b], [&b, &a]].map(|[a, b]| {
            in_closed_form(
                &a.surface,
                &a.extent,
                &b.surface,
                &b.extent,
                res,
                res.approx(),
            )
        })
    };
    assert_eq!(form(0.0), [true; 2]);
    for got in claims(0.0) {
        assert_eq!(got.len(), 1, "{got:?}");
        assert!(got[0] <= 0.5 * ZONE, "{got:?}");
    }
    for d in [8e-16, 1e-17, 1e-19, 1e-21, 1e-24] {
        let least = cbrt(7.0 * d);
        for d in [d, -d] {
            for got in claims(d) {
                assert!(got.iter().all(|c| *c >= least), "{d:e}: {got:?}, {least:e}");
            }
        }
    }
    // No mirror image, but the numbers do not tell it from two rings that share the tube circle there
    // (`ring_joint`), whose curves beside the touch are claimed of the surfaces alone.
    for d in [8e-16, -8e-16] {
        assert_eq!(form(d), [true; 2], "{d:e}");
        assert!(claims(d).iter().all(Vec::is_empty), "{d:e}");
    }
    for d in [1e-12, -1e-12] {
        assert_eq!(form(d), [false; 2], "{d:e}");
    }
}
